"""Every name a module of the package exports exists, so ``from bertini.<module> import *`` works."""
import importlib
import pkgutil

import pytest

import bertini


def _modules_with_exports():
    names = ['bertini']
    for module in pkgutil.walk_packages(bertini.__path__, 'bertini.'):
        if not module.name.rsplit('.', 1)[-1].startswith('_'):
            names.append(module.name)
    return names


@pytest.mark.parametrize('module_name', _modules_with_exports())
def test_every_exported_name_exists(module_name):
    module = importlib.import_module(module_name)
    exported = getattr(module, '__all__', [])
    missing = [name for name in exported if not hasattr(module, name)]
    assert not missing, '%s exports names it does not have: %s' % (module_name, missing)
