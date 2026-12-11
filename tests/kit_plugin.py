"""Register this package's crv_design plugin with the mu2e-fastsim kit for a test, as its entry point does when the
package is installed (the tests run from PYTHONPATH checkouts, where no entry point is registered). Import only after
mu2e-fastsim is known to be importable."""
from __future__ import annotations

from mu2efastsim.endpoints import kit as kitmod
from mu2efastsim.endpoints import plugins

FLAG_SETS = {"tables": "TABLE_TASKS", "delegated_only": "DELEGATED_ONLY", "mounted_body": "MOUNTED_BODIES"}


def use_plugin(monkeypatch, module):
    """Make `module` the kit's plugin for its tasks: the plugin lookup (parameter schema, routes, capabilities), the
    tasks, their delegates and their kit flags. The kit's TASKS, DELEGATES and flag sets are copies, restored after
    the test; call plugins.by_task.cache_clear() after it."""
    monkeypatch.setattr(plugins, "_entry_point_modules", lambda: [module])
    plugins.by_task.cache_clear()
    monkeypatch.setattr(kitmod, "TASKS", dict(kitmod.TASKS))
    monkeypatch.setattr(kitmod, "DELEGATES", dict(kitmod.DELEGATES))
    for name in FLAG_SETS.values():
        monkeypatch.setattr(kitmod, name, set(getattr(kitmod, name)))
    for task, flags in getattr(module, "KIT_FLAGS", {}).items():
        for flag in flags:
            getattr(kitmod, FLAG_SETS[flag]).add(task)
    module.register(kitmod.TASKS, kitmod.Task, kitmod.Resources, delegates=kitmod.DELEGATES,
                    mounted=dict(code_pin=kitmod._CODE_PIN, tables=kitmod._TABLES))
