"""Budget exhaustion is retryable; scientific validity failures are not."""
import threading
from types import SimpleNamespace

import numpy as np
import pytest

from pastrastack import binary_psf, measurement_batch
from pastrastack.binary_psf import PSFFitError, PSFEvaluationLimitError


def test_real_solver_retry_keeps_problem_and_recovers_flux(monkeypatch):
    y,x=np.indices((81,81))
    def star(cx,cy): return np.exp(-((x-cx)**2+(y-cy)**2)/8)
    image=40+2000*star(35,38)+600*star(43,41)
    reference=20+3000*star(40,40)
    original=binary_psf.least_squares
    calls=[]
    def limited_first(fun,start,**kwargs):
        calls.append((start.copy(),dict(kwargs)))
        if len(calls)==1: kwargs['max_nfev']=1
        return original(fun,start,**kwargs)
    monkeypatch.setattr(binary_psf,'least_squares',limited_first)
    progress=[]
    fit=measurement_batch.fit_system(image,'close_binary',[(35.3,38.2),(43.3,41.2)],(40,40),
        psf_image=reference,options=dict(psf_radius=16,fit_radius=16,fit_psf_width=True),progress=progress.append)
    assert [options['max_nfev'] for _,options in calls]==[250,1000]
    np.testing.assert_array_equal(calls[0][0],calls[1][0])
    for key in ('ftol','xtol','gtol','x_scale'):
        assert calls[0][1][key]==calls[1][1][key]
    np.testing.assert_array_equal(calls[0][1]['bounds'],calls[1][1]['bounds'])
    assert fit.amplitudes[1]/fit.amplitudes[0]==pytest.approx(.3,abs=.001)
    assert fit.metadata['evaluation_limit_retry']==dict(initial_budget=250,retry_budget=1000)
    assert any('stage' in p and 'larger budget' in p['stage'] for p in progress)


@pytest.mark.parametrize('message',['width bound','position bound','degenerate fit','PSF fitting cancelled.'])
def test_validity_failures_never_retry(monkeypatch,message):
    calls=[]
    def reject(*args,**kwargs):
        calls.append(kwargs['max_nfev'])
        raise PSFFitError(message)
    monkeypatch.setattr(measurement_batch,'fit_binary',reject)
    with pytest.raises(PSFFitError,match=message):
        measurement_batch.fit_system(None,'close_binary',[(1,1),(3,3)])
    assert calls==[250]


@pytest.mark.parametrize('second_error',[PSFEvaluationLimitError(1000),PSFFitError('width bound')])
def test_failed_retry_is_bounded_and_still_rejected(monkeypatch,second_error):
    calls=[]
    def reject(*args,**kwargs):
        calls.append(kwargs['max_nfev'])
        raise PSFEvaluationLimitError(250) if len(calls)==1 else second_error
    monkeypatch.setattr(measurement_batch,'fit_binary',reject)
    with pytest.raises(PSFFitError) as error:
        measurement_batch.fit_system(None,'close_binary',[(1,1),(3,3)])
    assert error.value is second_error
    assert calls==[250,1000]


def test_cancel_between_attempts_prevents_retry(monkeypatch):
    cancel=threading.Event(); calls=[]
    def reject(*args,**kwargs):
        calls.append(kwargs['max_nfev']); cancel.set()
        raise PSFEvaluationLimitError(250)
    monkeypatch.setattr(measurement_batch,'fit_binary',reject)
    with pytest.raises(PSFFitError,match='cancelled'):
        measurement_batch.fit_system(None,'close_binary',[(1,1),(3,3)],cancel=cancel)
    assert calls==[250]


def test_success_does_not_repeat_and_automatic_trials_are_unchanged(monkeypatch):
    calls=[]
    result=SimpleNamespace(metadata={})
    def solve(*args,**kwargs):
        calls.append(kwargs['max_nfev'])
        if kwargs['automatic']: raise PSFEvaluationLimitError(250)
        return result
    monkeypatch.setattr(measurement_batch,'fit_binary',solve)
    assert measurement_batch.fit_system(None,'close_binary',[(1,1),(3,3)]) is result
    assert calls==[250] and not result.metadata
    calls.clear()
    with pytest.raises(PSFEvaluationLimitError):
        measurement_batch.fit_system(None,'close_binary',[(1,1),(3,3)],options={'automatic':True})
    assert calls==[250]
