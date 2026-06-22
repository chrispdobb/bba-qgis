def classFactory(iface):
    from .plugin import BundleAdjustmentPlugin
    return BundleAdjustmentPlugin(iface)
