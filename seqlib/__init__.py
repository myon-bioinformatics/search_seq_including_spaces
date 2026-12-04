"""Helper modules of the sequence tools; ssis.py is the sole root entry point."""

def load_vendored(name, relpath):
    """Bind the checkout root and delegate trusted loading to locked cli_args."""
    import importlib.util
    import sys
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    key = "ssis_cli_args"
    source = (root / "vendor/cli_args.py").resolve(strict=True)
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, source)
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        try:
            spec.loader.exec_module(module)
        except BaseException:
            sys.modules.pop(key, None)
            raise
    provider = sys.modules[key]
    if Path(provider.__file__).resolve() != source:
        raise ImportError("cli_args already loaded from a different source")
    return provider.load_vendored(name, root / relpath)
