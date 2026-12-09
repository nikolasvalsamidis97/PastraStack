"""Lightweight console progress with no additional dependency."""

from time import monotonic
from contextvars import ContextVar
from contextlib import contextmanager

# Private listener for desktop workers; no public callback parameter is needed.
_listener = ContextVar('pastrastack_progress_listener', default=None)
_detail = ContextVar('pastrastack_progress_detail', default={})


@contextmanager
def _progress_scope(**detail):
    token = _detail.set({**_detail.get(), **detail})
    try:
        yield
    finally:
        _detail.reset(token)


def _progress_label(stage, done, total):
    detail = _detail.get()
    prefix = ''
    if detail.get('group'):
        if detail.get('group_count'):
            prefix = f"Group {detail['group_index']}/{detail['group_count']} · "
        prefix += detail['group']+' · '
    if detail.get('passes'):
        prefix += f"Pass {detail['pass_index']}/{detail['passes']} · rows {detail['row_start']+1}–{detail['row_stop']}/{detail['rows']} · "
    unit = 'exposure' if ('exposure' in stage.lower() or 'resampling' in stage.lower() or stage.startswith('Stacking') or stage in ('alignment','quality','reference')) else 'item'
    if stage == 'Rejecting science outliers':
        unit = 'row'
    return f'{prefix}{stage} · {unit} {done:,}/{total:,}'



def _source_changed(path):
    listener = _listener.get()
    if listener is not None and hasattr(listener, 'source'):
        listener.source(str(path))


def _progress_reporter(verbose=True, method='mean'):
    """Print throttled internal progress only when verbose is enabled."""
    previous_stage, last_print = None, float('-inf')
    labels = {
        'reference': 'Selecting reference exposure',
        'alignment': 'Aligning and measuring quality',
        'quality_reference': 'Selecting optional quality reference (no alignment)',
        'quality': 'Measuring quality (no alignment)',
        'resampling': 'Prepare storage',
        'saving': 'Save requested groups',
    }

    def report(stage, done, total):
        nonlocal previous_stage, last_print
        listener = _listener.get()
        if listener is not None:
            listener(stage, done, total)
        if not verbose:
            return
        now = monotonic()
        if stage == 'complete':
            print(f'PastraStack: complete — {done:,}/{total:,} exposures accepted.', flush=True)
        elif stage != previous_stage or done == total or now-last_print >= 1:
            label = _progress_label(labels.get(stage, stage), done, total)
            print(f'PastraStack: {label} ({100*done/max(total, 1):.0f}%)',
                  flush=True)
        else:
            return
        previous_stage, last_print = stage, now

    return report
