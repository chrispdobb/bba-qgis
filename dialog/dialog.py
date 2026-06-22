from pathlib import Path
import numpy as np

from qgis.PyQt import uic
from qgis.PyQt.QtWidgets import QDialog

from qgis.core import (
    QgsProject,
    QgsVectorLayer,
    QgsFeature,
    QgsGeometry,
    QgsPointXY,
    QgsField,
    QgsMapLayerProxyModel,
    QgsPoint
)
from qgis.PyQt.QtCore import QVariant

from ..core.bba import Model
from ..core.camera import Camera


UI_FILE = Path(__file__).parent.parent / "dialog" / "dialog.ui"

class MainDialog(QDialog):

    def __init__(self, iface):
        super().__init__()

        self.iface = iface
        uic.loadUi(str(UI_FILE), self)

        self.setup_ui()

        self.runButton.clicked.connect(self.run_adjustment)

    # -------------------------
    # UI setup
    # -------------------------
    def setup_ui(self):

        # only point layers allowed
        self.photoLayerCombo.setFilters(QgsMapLayerProxyModel.PointLayer)
        self.gcpLayerCombo.setFilters(QgsMapLayerProxyModel.PointLayer)

        # bind field combos to layers automatically
        self.photoLayerCombo.layerChanged.connect(self.photoIdCombo.setLayer)
        self.photoLayerCombo.layerChanged.connect(self.photoNameCombo.setLayer)

        self.gcpLayerCombo.layerChanged.connect(self.gcpIdCombo.setLayer)

    # -------------------------
    # Camera builder
    # -------------------------
    def build_camera(self):
        return Camera(
            focal=self.focalValue.value(),
            focal_std=self.focalStd.value(),

            center=np.array([
                self.x0Value.value(),
                self.y0Value.value()
            ]),

            center_std=np.array([
                self.x0Std.value(),
                self.y0Std.value()
            ]),

            radial_dist=np.array([
                self.k0Value.text(),
                self.k1Value.text(),
                self.k2Value.text()
            ], float),

            radial_dist_std=np.array([
                self.k0Std.text(),
                self.k1Std.text(),
                self.k2Std.text()
            ], float),

            sample_size=self.sampleSize.value(),

            shape=(
                self.length.value(),
                self.width.value()
            )
        )

    # -------------------------
    # Photo observations
    # -------------------------
    def build_photo_dict(self):

        photo_dict = {}

        layer = self.photoLayerCombo.currentLayer()

        if layer is None:
            return photo_dict

        id_field = self.photoIdCombo.currentField()
        name_field = self.photoNameCombo.currentField()

        for feat in layer.getFeatures():

            photo_name = str(feat[name_field])
            point_id = str(feat[id_field])

            pt = feat.geometry().asPoint()

            photo_dict.setdefault(photo_name, {})
            photo_dict[photo_name][point_id] = (pt.x(), -pt.y())

        return photo_dict

    # -------------------------
    # GCPs
    # -------------------------
    def build_gcp_dict(self):

        gcp_dict = {}

        layer = self.gcpLayerCombo.currentLayer()

        if layer is None:
            return gcp_dict

        id_field = self.gcpIdCombo.currentField()

        for feat in layer.getFeatures():

            point_id = str(feat[id_field])

            pt = feat.geometry().constGet()

            # assumes Z exists (otherwise you must adapt)
            gcp_dict[point_id] = (pt.x(), pt.y(), pt.z())

        return gcp_dict

    # -------------------------
    # Run adjustment
    # -------------------------
    def run_adjustment(self):

        camera = self.build_camera()
        photo_dict = self.build_photo_dict()
        gcp_dict = self.build_gcp_dict()

        model = Model.new(
            photo_dict=photo_dict,
            gcp_dict=gcp_dict,
            ground_std=self.gcpPrecision.value(),
            photo_std=self.photoPrecision.value(),
            camera=camera
        )

        iterations = model.adjust()
        self.show_footprints(model)
        self.show_eops(model)

        self.iface.messageBar().pushInfo(
            "Bundle Adjustment",
            f"Converged in {iterations} iterations"
        )

    def show_footprints(self, model):
        footprints = model.footprint()

        layer = QgsVectorLayer(
            "Polygon?crs=" + self.gcpLayerCombo.currentLayer().crs().authid(),
            "Bundle Adjustment Footprints",
            "memory"
        )

        provider = layer.dataProvider()

        provider.addAttributes([
            QgsField("photo", QVariant.String)
        ])
        layer.updateFields()

        features = []

        for photo_name, corners in footprints.items():

            ring = [QgsPointXY(x, y) for x, y, _ in corners]

            # ensure polygon is closed
            if ring[0] != ring[-1]:
                ring.append(ring[0])

            feat = QgsFeature(layer.fields())
            feat["photo"] = photo_name

            feat.setGeometry(
                QgsGeometry.fromPolygonXY([ring])
            )

            features.append(feat)

        provider.addFeatures(features)
        layer.updateExtents()

        QgsProject.instance().addMapLayer(layer)

    def show_eops(self, model):
        gcp_layer = self.gcpLayerCombo.currentLayer()
        crs = gcp_layer.crs()

        layer = QgsVectorLayer(
            f"PointZ?crs={crs.authid()}",
            "Bundle Adjustment EOPs",
            "memory"
        )

        provider = layer.dataProvider()

        provider.addAttributes([
            QgsField("photo", QVariant.String),
            QgsField("omega", QVariant.Double),
            QgsField("phi", QVariant.Double),
            QgsField("kappa", QVariant.Double),
        ])

        layer.updateFields()

        feats = []

        for photo in model.photos:
            feat = QgsFeature(layer.fields())

            name = photo["name"]
            if isinstance(name, bytes):
                name = name.decode()

            x, y, z = photo["xyz"]
            o, p, k = photo["opk"]

            feat["photo"] = name
            feat["omega"] = float(o)
            feat["phi"] = float(p)
            feat["kappa"] = float(k)

            feat.setGeometry(
                QgsGeometry.fromPoint(
                    QgsPoint(
                        float(x),
                        float(y),
                        float(z)
                    )
                )
            )

            feats.append(feat)

        provider.addFeatures(feats)
        layer.updateExtents()

        QgsProject.instance().addMapLayer(layer)
