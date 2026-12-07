"""Lightweight console progress with no additional dependency."""

from time import monotonic
from contextvars import ContextVar

# Private listener for desktop workers; no public callback parameter is needed.
_listener = ContextVar('pastrastack_progress_listener', default=None)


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
        'resampling': 'Drizzling exposures' if method == 'drizzle' else 'Resampling exposures',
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
            label = labels.get(stage, stage)
            print(f'PastraStack: {label}: {done:,}/{total:,} ({100*done/max(total, 1):.0f}%)',
                  flush=True)
        else:
            return
        previous_stage, last_print = stage, now

    return report
