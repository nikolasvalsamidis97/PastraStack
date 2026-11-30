"""Process-local validation prototype for reusing detection background statistics.

The production pipeline and installed package are not edited. For non-core
alignment, _align_frames already supplies a catalogue for each batch exposure.
Its background/noise calculation is identical to locate_core's default one.
"""
from contextlib import contextmanager
from unittest.mock import patch


@contextmanager
def reuse_background_statistics():
    import pastrastack.pipeline as pipeline
    original_align=pipeline._align_frames
    original_locate=pipeline.locate_core
    pending=[]
    def align_and_remember(*args,**kwargs):
        if pending:raise AssertionError('Unconsumed statistics from previous batch')
        aligned=original_align(*args,**kwargs)
        if aligned.config.model!='core':
            pending.extend((cat.background,cat.noise) for diagnostic,cat in zip(aligned.diagnostics[1:],aligned.catalogs[1:]) if diagnostic.accepted)
        return aligned
    def locate_with_existing(frame,predicted,config,**kwargs):
        if kwargs.get('background') is None or kwargs.get('noise') is None:
            if pending:
                background,noise=pending.pop(0)
                kwargs['background']=background;kwargs['noise']=noise
        return original_locate(frame,predicted,config,**kwargs)
    with patch.object(pipeline,'_align_frames',align_and_remember),patch.object(pipeline,'locate_core',locate_with_existing):
        yield
    if pending:raise AssertionError('Unused background statistics at end of pipeline')
