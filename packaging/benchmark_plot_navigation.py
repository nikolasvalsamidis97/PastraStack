"""Measure Tk navigation paint cost at identical window sizes.

Run against before/after source via PYTHONPATH. Flush the pending coalesced
repaint to measure actual rasterization/native transfer (excludes the event
batching interval). No user files or preferences are opened.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace
import tkinter as tk
import numpy as np
from astropy.visualization import ImageNormalize,AsinhStretch
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from pastrastack.gui_plot_gestures import install_plot_gestures


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--image-size',type=int,default=1024)
    args=parser.parse_args()
    if not 16<=args.image_size<=4096:parser.error('Use an image size between 16 and 4096')
    root=tk.Tk();root.geometry('1400x820');report={}
    failures=[];root.report_callback_exception=lambda t,v,tb:failures.append(str(v))
    try:
        for panels in (1,3):
            fig=Figure(figsize=(14,8),dpi=100,layout='constrained')
            canvas=FigureCanvasTkAgg(fig,master=root)
            canvas.get_tk_widget().pack(fill='both',expand=True)
            raw=np.random.default_rng(42).normal(size=(args.image_size,args.image_size))
            for i in range(panels):
                ax=fig.add_subplot(1,panels,i+1)
                ax.imshow(raw,origin='lower',norm=ImageNormalize(vmin=-3,vmax=3,stretch=AsinhStretch()))
                ax.set(xlabel='Stack x (pixels)',ylabel='Stack y (pixels)',title='Navigation timing')
            gestures=install_plot_gestures(canvas);root.update();canvas.draw()
            for mode in ('zoom','pan'):
                times=[]
                if mode=='pan':
                    x,y=ax.bbox.get_points().mean(axis=0)
                    gestures.press(SimpleNamespace(inaxes=ax,button=3,x=x,y=y))
                for i in range(14):
                    started=perf_counter()
                    if mode=='zoom':gestures.scroll(SimpleNamespace(inaxes=ax,step=(-1)**i,xdata=500,ydata=500))
                    else:gestures.motion(SimpleNamespace(x=x+i*2,y=y+i))
                    timer=getattr(gestures,'_draw_timer',None)
                    if timer is not None:
                        canvas.get_tk_widget().after_cancel(timer);gestures._draw_pending()
                    root.update()
                    if i>=2:times.append(perf_counter()-started)
                report[f'{mode}_{panels}_panels']=dict(seconds=times,canvas_pixels=list(canvas.get_width_height(physical=True)))
                if mode=='pan':gestures.release(SimpleNamespace(button=3))
                if hasattr(gestures,'_finish'):
                    if gestures._finish_timer is not None:canvas.get_tk_widget().after_cancel(gestures._finish_timer)
                    gestures._finish()
                root.update()
            np.testing.assert_array_equal(raw,ax.images[0].get_array())
            if hasattr(gestures,'close'):gestures.close()
            canvas.get_tk_widget().destroy()
        assert not failures,failures
    finally:root.destroy()
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:round(np.median(v['seconds'])*1000,1) for k,v in report.items()},indent=2))


if __name__=='__main__':main()
