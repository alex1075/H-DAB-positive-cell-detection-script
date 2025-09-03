/****************************************************************************************
 * Peak-DAB positive-cell analysis (QuPath ≥ 0.6.0, arm64 macOS)
 *
 * – Examine the CONTROL slide only at the pixel level (no cell detection)
 *   • convert to H-DAB
 *   • build histogram of the DAB channel (ignoring bright background)
 *   • take the modal value  →  threshold
 *
 * – Detect cells in the TREATMENT slide
 * – Measure “Nucleus: DAB OD mean”, classify cells using the threshold
 * – Save everything back to the project
 *
 * Author : Alex Hunt
 * Date   : 2025-09-03
 ****************************************************************************************/

import qupath.fx.dialogs.Dialogs
import qupath.lib.gui.QuPathGUI
import javafx.application.Platform
import java.util.concurrent.CountDownLatch
import qupath.lib.objects.PathObjects
import qupath.lib.regions.ImagePlane
import qupath.lib.regions.RegionRequest
import qupath.lib.roi.ROIs
import static qupath.lib.gui.scripting.QPEx.*

/* ──────────────────────────────────────────────────────────────────────────────── */
/* Small helpers                                                                   */
def viewer = QuPathGUI.getInstance()?.getViewer()
def showImage = { img ->
    if (!viewer) return
    def latch = new CountDownLatch(1)
    Platform.runLater({ try { viewer.setImageData(img) } finally { latch.countDown() } })
    latch.await()
}
def prepareImage = {
    setImageType('BRIGHTFIELD_H_DAB')
    if (getAnnotationObjects().isEmpty()) {
        def s = getCurrentImageData().getServer()
        addObject(PathObjects.createAnnotationObject(
            ROIs.createRectangleROI(0, 0, s.width, s.height, ImagePlane.getDefaultPlane())))
    }
    selectAnnotations()
}
def addCellDAB = { runPlugin('qupath.lib.algorithms.IntensityFeaturesPlugin',
                             [region:'Nucleus', pixelSizeMicrons:0.5,
                              tileSizeMicrons:25, stats:'MEAN']) }
def getMeas = { ml, name ->
    def v = ml.metaClass.respondsTo(ml,'getValue',String)            ? ml.getValue(name)
          : ml.metaClass.respondsTo(ml,'getMeasurementValue',String) ? ml.getMeasurementValue(name)
          : Double.NaN
    v instanceof Number ? v : Double.NaN
}

/* ──────────────────────────────────────────────────────────────────────────────── */
/* Choose reasonable parameter sets for cell detection                             */
def makeParamSets = { img ->
    def cal = img.getServer().getPixelCalibration()
    def usePx = !cal.hasPixelSizeMicrons() || Double.isNaN(cal.pixelWidthMicrons)

    usePx ? [
        [name:'Default-PX',   params:[requestedPixelSize:2, backgroundRadius:40, medianRadius:0,
                                     sigma:7.5, minArea:50, maxArea:2000, threshold:0.10,
                                     maxBackground:2, watershedPostProcess:true,
                                     cellExpansion:6, includeNuclei:true,
                                     smoothBoundaries:true, makeMeasurements:true]],
        [name:'Sensitive-PX', params:[requestedPixelSize:2, backgroundRadius:40, medianRadius:0,
                                     sigma:7.5, minArea:25, maxArea:4000, threshold:0.07,
                                     maxBackground:3, watershedPostProcess:true,
                                     cellExpansion:6, includeNuclei:true,
                                     smoothBoundaries:true, makeMeasurements:true]]
    ] : [
        [name:'Default',      params:[requestedPixelSizeMicrons:0.5, backgroundRadiusMicrons:8,
                                     medianRadiusMicrons:0, sigmaMicrons:1.5,
                                     minAreaMicrons:10, maxAreaMicrons:400, threshold:0.10,
                                     maxBackground:2, watershedPostProcess:true,
                                     cellExpansionMicrons:6, includeNuclei:true,
                                     smoothBoundaries:true, makeMeasurements:true]],
        [name:'Sensitive',    params:[requestedPixelSizeMicrons:0.5, backgroundRadiusMicrons:8,
                                     medianRadiusMicrons:0, sigmaMicrons:1.5,
                                     minAreaMicrons:5, maxAreaMicrons:800, threshold:0.07,
                                     maxBackground:3, watershedPostProcess:true,
                                     cellExpansionMicrons:6, includeNuclei:true,
                                     smoothBoundaries:true, makeMeasurements:true]]
    ]
}

/* ──────────────────────────────────────────────────────────────────────────────── */
/* Core: find the modal (most frequent) DAB OD value on the control slide          */
def findPeakDAB = { imgData ->

    /* --- tweakable parameters -------------------------------------------------- */
    final double downsample = 16           // analyse the slide at 1/16 resolution
    final int    nBins      = 512          // histogram bins
    final double bgCutoff   = 0.03         // ignore OD values lighter than this
    /* --------------------------------------------------------------------------- */

    // Read a down-sampled RGB image of the whole slide
    def server = imgData.getServer()
    def req    = RegionRequest.createInstance(server.getPath(), downsample,
                      0, 0, server.getWidth(), server.getHeight())
    def bi = server.readBufferedImage(req)

    /*  Default QuPath DAB stain vector  (already normalised by QuPath)           */
    final double vR = 0.268, vG = 0.570, vB = 0.776

    double vmax = 0.75                     // sensible upper limit for DAB OD
    double binWidth = vmax / nBins
    double[] hist = new double[nBins]

    // Build histogram
    for (int y = 0; y < bi.height; y++) {
        for (int x = 0; x < bi.width; x++) {
            int argb = bi.getRGB(x, y)
            int r = (argb >> 16) & 0xff
            int g = (argb >>  8) & 0xff
            int b =  argb        & 0xff
            double rOD = -Math.log((r + 1) / 256.0)
            double gOD = -Math.log((g + 1) / 256.0)
            double bOD = -Math.log((b + 1) / 256.0)
            double dab = rOD * vR + gOD * vG + bOD * vB
            if (dab < bgCutoff || dab >= vmax)
                continue
            int bin = (int)(dab / binWidth)
            hist[bin]++
        }
    }

    // 1-2-1 smoothing for robustness
    double[] smooth = new double[nBins]
    for (int i = 1; i < nBins-1; i++)
        smooth[i] = 0.25*hist[i-1] + 0.5*hist[i] + 0.25*hist[i+1]

    // locate the modal bin
    int mode = 0
    for (int i = 1; i < nBins; i++)
        if (smooth[i] > smooth[mode]) mode = i

    double peak = (mode + 0.5) * binWidth   // centre of modal bin
    return peak
}

/* ──────────────────────────────────────────────────────────────────────────────── */
/* MAIN                                                                            */
def project = getProject()
if (!project) { Dialogs.showMessageDialog("Error", "No project open."); return }
if (project.imageList.size() < 2) {
    Dialogs.showMessageDialog("Error", "Need at least two images in the project."); return
}

/* Ask user which slides are control & treatment                                    */
def names = project.imageList*.imageName
def ctrlName = Dialogs.showChoiceDialog("Control", "Select the CONTROL slide:",
                                        names, names[0])
if (!ctrlName) return
def tgtName  = Dialogs.showChoiceDialog("Treatment", "Select the TREATMENT slide:",
                                        names.findAll { it != ctrlName },
                                        names.find { it != ctrlName })
if (!tgtName) return

def ctrlEntry = project.imageList.find { it.imageName == ctrlName }
def tgtEntry  = project.imageList.find { it.imageName == tgtName }

/* ------------------------------ CONTROL ---------------------------------------- */
def ctrlData = ctrlEntry.readImageData()
showImage(ctrlData); setBatchProjectAndImage(project, ctrlData)
setImageType('BRIGHTFIELD_H_DAB')

double peakDAB = findPeakDAB(ctrlData)
println "Modal (peak) DAB OD on control = ${String.format('%.4f', peakDAB)}"

/* ------------------------------ TREATMENT -------------------------------------- */
def tgtData = tgtEntry.readImageData()
showImage(tgtData); setBatchProjectAndImage(project, tgtData)

prepareImage(); clearDetections()

// pick best of the parameter sets (largest cell count)
def best = [count:0, params:null]
makeParamSets(tgtData).each { ps ->
    clearDetections(); selectAnnotations()
    runPlugin('qupath.imagej.detect.cells.PositiveCellDetection', ps.params)
    if (getCellObjects().size() > best.count)
        best = [count:getCellObjects().size(), params:ps.params]
}
println "Using parameter set: " + (best.params?.name ?: 'default')

clearDetections(); selectAnnotations()
runPlugin('qupath.imagej.detect.cells.PositiveCellDetection', best.params)
addCellDAB()

// find the column that contains “DAB” & “MEAN”
def dabCol = getCellObjects().find()?.measurementList?.measurementNames
             ?.find { it.toUpperCase().contains('DAB') && it.toUpperCase().contains('MEAN') }
if (!dabCol) {
    Dialogs.showMessageDialog("Error", "Could not find a DAB-mean measurement."); return
}
println "Classifying using column: $dabCol"

setCellIntensityClassifications(dabCol, peakDAB)
tgtEntry.saveImageData(tgtData)

/* ------------------------------ FINISHED --------------------------------------- */
Dialogs.showMessageDialog("Complete",
    "Finished!\nModal DAB OD (threshold) :  ${String.format('%.4f', peakDAB)}\n" +
    "Column used                    :  $dabCol\n" +
    "Cells classified               :  ${getCellObjects().size()}")
