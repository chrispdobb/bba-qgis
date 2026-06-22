from qgis.PyQt.QtGui import QAction

from .dialog.dialog import MainDialog

class BundleAdjustmentPlugin:

    def __init__(self, iface):
        self.iface = iface
        self.action = None

    def initGui(self):

        self.action = QAction(
            "Bundle Adjustment",
            self.iface.mainWindow()
        )

        self.action.triggered.connect(self.run)

        self.iface.addPluginToMenu(
            "&Photogrammetry",
            self.action
        )

        self.iface.addToolBarIcon(self.action)

    def unload(self):

        if self.action is not None:
            self.iface.removePluginMenu(
                "&Photogrammetry",
                self.action
            )

            self.iface.removeToolBarIcon(
                self.action
            )

    def run(self):

        dlg = MainDialog(self.iface)
        dlg.exec()
