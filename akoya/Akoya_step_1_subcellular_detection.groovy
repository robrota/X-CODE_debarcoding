import qupath.lib.objects.PathCellObject
import qupath.lib.objects.PathAnnotationObject
import java.text.SimpleDateFormat

// ==================================================
// SUBCELLULAR DETECTION + EXPORT (generic template)
// Input : selected annotation(s); if none selected, ALL annotations in the image
// Output: one CSV per annotation, saved in outputDir
// ==================================================

// --------------------------------------------------
// SETTINGS  (edit this block only)
// --------------------------------------------------

// Output folder. null = "<project folder>/exports" (or your home folder if there is no project)
def outputDir = null          // example: "C:/my_results/run1"

// Channels to run subcellular detection on (example: 2 to 19)
def channelsToDetect = (2..19)

// Detection threshold. n is an example value; use it for all channels...
def n = 10.0
// ...or override individual channels (channel number : threshold), e.g. [4: 100.0, 8: 25.0]
def channelThresholds = [:]

// Spot settings (example values)
def spotSizeMicrons = 1.0
def minSpotSizeMicrons = 0.5
def maxSpotSizeMicrons = 2.0

// --------------------------------------------------
// INPUT: ANNOTATIONS
// --------------------------------------------------
def annotations = getSelectedObjects().findAll { it instanceof PathAnnotationObject }
if (annotations.isEmpty())
    annotations = getAnnotationObjects()
if (annotations.isEmpty()) {
    println "❌ No annotations found. Draw or select an annotation first."
    return
}

def cellsByAnnotation = [:]
annotations.each { a ->
    def cells = a.getDescendantObjects().findAll { it instanceof PathCellObject }
    if (!cells.isEmpty()) cellsByAnnotation[a] = cells
}
if (cellsByAnnotation.isEmpty()) {
    println "❌ No cells found inside the annotation(s)."
    return
}
println "✅ Annotations with cells: ${cellsByAnnotation.size()}"

// --------------------------------------------------
// STEP 1: SUBCELLULAR DETECTION
// --------------------------------------------------
setImageType('FLUORESCENCE')

def imageData = getCurrentImageData()
def server = imageData.getServer()
int nChannels = server.nChannels()

// Build the plugin parameters for every channel in the image (-1 = skip)
def detectionLines = (1..nChannels).collect { c ->
    def value = channelsToDetect.contains(c) ? (channelThresholds.containsKey(c) ? channelThresholds[c] : n) : -1.0
    "  \"detection[Channel ${c}]\": ${value as double}"
}.join(",\n")

def params = """{
${detectionLines},
  "doSmoothing": true,
  "splitByIntensity": true,
  "splitByShape": true,
  "spotSizeMicrons": ${spotSizeMicrons},
  "minSpotSizeMicrons": ${minSpotSizeMicrons},
  "maxSpotSizeMicrons": ${maxSpotSizeMicrons},
  "includeClusters": true
}"""

def allCells = cellsByAnnotation.values().flatten().unique()
selectObjects(allCells)

println "🔬 Running subcellular detection on ${allCells.size()} cells..."
runPlugin('qupath.imagej.detect.cells.SubcellularDetection', params)
println "✅ Subcellular detection finished"

fireHierarchyUpdate()

// --------------------------------------------------
// STEP 2: EXPORT
// --------------------------------------------------
def channelKeys = channelsToDetect.collect { "Subcellular: Channel ${it}: Num spots estimated".toString() }

def cal = server.getPixelCalibration()
def pixelWidth = cal.getPixelWidthMicrons()
def pixelHeight = cal.getPixelHeightMicrons()

// Output folder
if (outputDir == null) {
    def projectBase = getProject()?.getPath()?.getParent()?.toFile()
    outputDir = new File(projectBase ?: new File(System.getProperty("user.home")), "exports").getAbsolutePath()
}
mkdirs(outputDir)

def clean = { String s -> s.replaceAll("[\\\\/:*?\"<>|]", "_") }
def imageName = clean(getProjectEntry()?.getImageName() ?: server.getMetadata().getName() ?: "image")
def timestamp = new SimpleDateFormat("yyyyMMdd_HHmmss").format(new Date())

int annIndex = 0
cellsByAnnotation.each { annotation, _ ->
    annIndex++
    def annotationName = clean(annotation.getName() ?: "Annotation_${annIndex}")
    def cells = annotation.getDescendantObjects().findAll { it instanceof PathCellObject }
    def outputFile = new File(outputDir, "${imageName}_${annotationName}_${timestamp}.csv")

    outputFile.withWriter("UTF-8") { w ->
        w.println((["Image", "Object ID", "Parent", "Centroid X µm", "Centroid Y µm"] + channelKeys).join(","))

        cells.each { cell ->
            def roi = cell.getROI()
            def m = cell.getMeasurementList()

            def row = [
                    imageName,
                    cell.getID(),
                    annotationName,
                    roi.getCentroidX() * pixelWidth,
                    roi.getCentroidY() * pixelHeight
            ]
            channelKeys.each { key ->
                def v = m.get(key)
                row << (v == null || Double.isNaN(v as double) ? 0 : v)
            }
            w.println(row.join(","))
        }
    }
    println "📝 ${cells.size()} cells -> ${outputFile.absolutePath}"
}

println "✅ DONE"
