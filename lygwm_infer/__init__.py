"""LY-GWM A54924h fixed-weight exploratory inference."""
__version__ = '0.1.0'
RELEASE_VERSION = 'LYGWM-A54924H-ResearchPreview-0.1.0-dev04051'
__all__ = ['InferenceModel', 'RELEASE_VERSION', '__version__']


def __getattr__(name):
    if name == 'InferenceModel':
        from .infer import InferenceModel
        return InferenceModel
    raise AttributeError(name)
