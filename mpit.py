"""MPIT optical reconstruction and published-data benchmarks."""
import argparse, json, hashlib, platform, sys, time
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import scipy
from skimage.transform import radon
import skimage

from slab_benchmark import run_glass_benchmark
from electron_backscatter import run_electron_backscatter
from projection_calibration import run_projection_calibration
from material_reconstruction import filtered_backprojection, run_material_reconstruction
from published_optical_pilot import run_published_optical_pilot
from optical_view_benchmark import run_optical_view_benchmark
from regularization_study import PHANTOMS as STUDY_PHANTOMS, run_regularization_study
from spectral_sweep import run_spectral_sweep

VERSION='0.1.5'
# Illustrative attenuation coefficients per pixel, NOT measured material properties.
MU=np.array([[.045,.015],[.020,.050]])
N=64
DISKS=[(-12.,-7.,8.,0),(11.,8.,7.,1),(7.,-15.,4.,0)]

def chord_data(theta, n=N, disks=DISKS):
    """Analytic continuous-disk projections, independent of pixel reconstruction."""
    s=np.arange(n)-n//2
    t=np.deg2rad(theta)
    out=np.zeros((2,n,len(theta)))
    for x,y,r,m in disks:
        dist=s[:,None]-(x*np.cos(t)-y*np.sin(t))[None,:]
        out[m]+=2*np.sqrt(np.maximum(0,r*r-dist**2))
    return out

def phantom(n=N, disks=DISKS):
    y,x=np.indices((n,n));x=x-n//2;y=y-n//2
    p=np.zeros((2,n,n))
    for cx,cy,r,m in disks:p[m]+=((x-cx)**2+(y-cy)**2<=r*r)
    return p

def validate():
    """Deterministic analytical checks and an independent stochastic slab test."""
    checks={}
    ang=np.array([0.,90.]); p=chord_data(ang,disks=[(0,0,5,0)])
    checks['central_chord_exact']=bool(np.allclose(p[0,N//2],10))
    checks['empty_specimen']=bool(np.all(chord_data(ang,disks=[])==0))
    checks['zero_absorption_transmission']=bool(np.exp(0)==1)
    checks['rotation_symmetry']=bool(np.allclose(p[0,:,0],p[0,:,1]))
    checks['spectral_matrix_rank']=bool(np.linalg.matrix_rank(MU)==2)
    # Independent event-level exponential free paths vs analytic Beer-Lambert law.
    r=np.random.default_rng(54321); m=.07; L=10.; k=100000
    obs=np.mean(r.exponential(1/m,k)>L); expected=np.exp(-m*L)
    sigma=np.sqrt(expected*(1-expected)/k)
    checks['independent_slab_mc_5sigma']=bool(abs(obs-expected)<5*sigma)
    # Independent discretized ray projection vs continuous chord model; allow pixelization.
    p2=phantom(); a=np.array([0.,30.,90.,135.]); exact=chord_data(a)
    pixel=np.stack([radon(z,theta=a,circle=True) for z in p2])
    rel=float(np.linalg.norm(pixel-exact)/np.linalg.norm(exact))
    checks['pixel_vs_continuous_projection']=bool(rel<.2)
    return {'level':'software and analytical checks only; external experimental validation pending','passed':all(checks.values()),'checks':checks,'slab_mc':float(obs),'slab_analytic':float(expected),'slab_sigma':float(sigma),'projection_relative_error':rel}

def reconstruct(proj,theta):
    return filtered_backprojection(proj, theta, N)

def run(angles=60, photons=20000, seed=42, root='runs'):
    if not 12<=angles<=360 or not 100<=photons<=10000000:raise ValueError('angles 12–360; photons 100–10,000,000')
    audit=validate()
    if not audit['passed']:raise RuntimeError('Validation failed; run blocked: '+str(audit))
    theta=np.linspace(0,180,angles,endpoint=False); truth=phantom(); paths=chord_data(theta)
    ideal=np.einsum('wm,mia->wia',MU,paths); rng=np.random.default_rng(seed)
    report={}; saved={}; stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'); folder=Path(root)/stamp; folder.mkdir(parents=True)
    for label,w in [('one_band',1),('two_bands',2)]:
        budget=np.array([photons] if w==1 else [photons//2,photons-photons//2])[:,None,None]
        p=np.exp(-ideal[:w]); detected=rng.binomial(budget,p)
        measured=-np.log(np.clip((detected+.5)/(budget+.5),1e-12,1))
        unmixed=np.einsum('mw,wia->mia',np.linalg.pinv(MU[:w]),measured)
        rec=np.maximum(reconstruct(unmixed,theta),0)
        err=float(np.sqrt(np.mean((rec-truth)**2)))
        # Evaluate in an independent, unmeasured set of angles with pixel forward operator.
        hold=np.array([13.7,47.3,101.1,154.6])+0.00001
        pred=np.stack([radon(z,theta=hold,circle=True) for z in rec]); actual=chord_data(hold)
        report[label]={'rmse':err,'heldout_material_path_relative_error':float(np.linalg.norm(pred-actual)/np.linalg.norm(actual)), 'photons_per_ray_total':int(photons),'rank':int(np.linalg.matrix_rank(MU[:w]))}
        saved[label+'_counts']=detected;saved[label+'_incident']=budget;saved[label+'_reconstruction']=rec
        if np.any(detected<0) or np.any(detected>budget) or not np.isfinite(rec).all():raise RuntimeError('Run invariant failed')
    np.savez_compressed(folder/'data.npz',truth=truth,angles=theta,analytic_paths=paths,attenuation=MU,**saved)
    datahash=hashlib.sha256((folder/'data.npz').read_bytes()).hexdigest()
    manifest={'version':VERSION,'timestamp_utc':stamp,'model':'synthetic 2D optical transmission; no scattering, refraction, real material constants or electron transport','seed':seed,'angles':angles,'photons_per_ray':photons,'software':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'scikit-image':skimage.__version__},'code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'data_sha256':datahash,'validation':audit,'results':report,'scientific_status':'illustrative; not externally validated'}
    (folder/'manifest.json').write_text(json.dumps(manifest,indent=2));return folder,manifest

def gui():
    import tkinter as tk
    from tkinter import messagebox, ttk
    from concurrent.futures import ThreadPoolExecutor
    import matplotlib
    matplotlib.use('TkAgg')
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    root=tk.Tk();root.title(f'MPIT Research - v{VERSION}');root.geometry('960x720')
    ex=ThreadPoolExecutor(max_workers=2); top=ttk.Frame(root,padding=10);top.pack(fill='x')
    ttk.Label(top,text='Optical transmission benchmarks').pack(anchor='w')
    settings=ttk.Frame(top);settings.pack(fill='x',pady=8); av=tk.StringVar(value='60');pv=tk.StringVar(value='20000');sv=tk.StringVar(value='42')
    for title,var in [('Angles',av),('Photons/ray',pv),('Seed',sv)]:
        ttk.Label(settings,text=title).pack(side='left');ttk.Entry(settings,textvariable=var,width=9).pack(side='left',padx=5)
    status=tk.StringVar(value='Checking...');ttk.Label(top,textvariable=status).pack(anchor='w');results=tk.StringVar(value='');ttk.Label(top,textvariable=results,wraplength=900).pack(anchor='w')
    fig=Figure(figsize=(9,5)); canvas=FigureCanvasTkAgg(fig,master=root);canvas.get_tk_widget().pack(fill='both',expand=True)
    def poll(f,done):
        if f.done():
            try:done(f.result())
            except Exception as e:status.set('ERROR: '+str(e));button.configure(state='disabled')
        else:root.after(100,poll,f,done)
    def check():
        def done(a):
            status.set('Analytical checks PASS; external validation PENDING' if a['passed'] else 'Validation FAILED — blocked');button.configure(state='normal' if a['passed'] else 'disabled')
        poll(ex.submit(validate),done)
    def start():
        try:args=(int(av.get()),int(pv.get()),int(sv.get()))
        except ValueError:status.set('Use integer settings');return
        button.configure(state='disabled');status.set('Running simulation and independent checks...')
        def done(out):
            folder,m=out;d=np.load(folder/'data.npz');fig.clear()
            for j,(name,arr) in enumerate([('Ground truth',d['truth']),('One band',d['one_band_reconstruction']),('Two bands',d['two_bands_reconstruction'])]):
                for k in range(2):
                    ax=fig.add_subplot(2,3,k*3+j+1);ax.imshow(arr[k],vmin=0,vmax=1,cmap='viridis');ax.set_title(f'{name} / basis {k+1}',fontsize=9);ax.axis('off')
            fig.tight_layout();canvas.draw();results.set(f"One-band RMSE {m['results']['one_band']['rmse']:.4f}; two-band RMSE {m['results']['two_bands']['rmse']:.4f}. Saved: {folder}");check()
        poll(ex.submit(run,*args),done)
    def show_glass_benchmark():
        try:
            path, report = run_glass_benchmark()
        except (OSError, ValueError) as error:
            messagebox.showerror('440 nm glass benchmark', str(error), parent=root)
            return
        result = report['held_out']
        messagebox.showinfo(
            '440 nm glass benchmark',
            f"Held-out sample: {result['nominal_thickness_mm']:.1f} mm\n"
            f"Predicted transmission: {result['predicted_transmittance_percent']:.3f}%\n"
            f"Published measurement: {result['measured_transmittance_percent']:.3f}%\n"
            f"Measured minus predicted: {result['measured_minus_predicted_percentage_points']:+.3f} percentage points\n\n"
            f"Exploratory comparison. {report['assessment']['reason']}\n\n"
            f'Saved: {path}',
            parent=root,
        )

    button=ttk.Button(settings,text='Run synthetic benchmark',command=start,state='disabled');button.pack(side='left',padx=10)
    ttk.Button(settings, text='Run 440 nm glass benchmark', command=show_glass_benchmark).pack(side='left')
    check();root.protocol('WM_DELETE_WINDOW',lambda:(ex.shutdown(wait=False,cancel_futures=True),root.destroy()));root.mainloop()

if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--validate', action='store_true')
    p.add_argument('--demo', action='store_true')
    p.add_argument('--glass-benchmark', action='store_true', help='Run the published 440 nm glass comparison.')
    p.add_argument('--calibrate-projections', type=Path, metavar='SCAN.npz', help='Calibrate a raw optical scan bundle.')
    p.add_argument('--reconstruct-projections', type=Path, metavar='CALIBRATION.npz', help='Reconstruct calibrated optical projections.')
    p.add_argument('--material-calibration', type=Path, metavar='MATERIALS.json', help='Independent coefficients and geometry for reconstruction.')
    p.add_argument('--ridge-strength', type=float, default=0.0, help='Optional dimensionless ridge strength for two-band reconstruction.')
    p.add_argument('--spectral-sweep', action='store_true', help='Compare synthetic acquisition arms at matched budgets.')
    p.add_argument('--regularization-study', action='store_true', help='Select and evaluate ridge on separate synthetic phantoms.')
    p.add_argument('--published-optical-pilot', type=Path, metavar='ZENODO.zip', help='Replay the published single-band optical CT baseline.')
    p.add_argument('--electron-backscatter', type=Path, metavar='DATA_DIRECTORY',
                   help='Compare 20 keV electron backscatter predictions with extracted Akbari energy tables.')
    p.add_argument('--optical-view-benchmark', type=Path, metavar='REPLAY_DIRECTORY',
                   help='Score angular coverage on held-out views of the published optical CT replay.')
    p.add_argument('--angles', type=int, default=60)
    p.add_argument('--photons', type=int, default=20000)
    p.add_argument('--seed', type=int, default=42)
    a = p.parse_args()
    if (a.reconstruct_projections is None) != (a.material_calibration is None):
        p.error('--reconstruct-projections and --material-calibration must be supplied together')
    if a.ridge_strength != 0 and a.reconstruct_projections is None:
        p.error('--ridge-strength requires --reconstruct-projections')
    analysis_modes = (a.reconstruct_projections is not None, a.spectral_sweep,
                      a.regularization_study, a.published_optical_pilot is not None,
                      a.electron_backscatter is not None, a.optical_view_benchmark is not None)
    if any(analysis_modes):
        if sum((*analysis_modes, a.calibrate_projections is not None, a.glass_benchmark, a.demo, a.validate)) != 1:
            p.error('reconstruction and benchmarking each run as a separate mode')
        try:
            if a.reconstruct_projections is not None:
                path, report = run_material_reconstruction(a.reconstruct_projections, a.material_calibration,
                                                           ridge_strength=a.ridge_strength)
            elif a.published_optical_pilot is not None:
                path, report = run_published_optical_pilot(a.published_optical_pilot)
            elif a.electron_backscatter is not None:
                path, report = run_electron_backscatter(a.electron_backscatter)
                report = {key: value for key, value in report.items() if key != 'rows'}
            elif a.optical_view_benchmark is not None:
                path, report = run_optical_view_benchmark(a.optical_view_benchmark)
                report = {key: value for key, value in report.items() if key != 'trials'}
            else:
                if not 12 <= a.angles <= 360:
                    p.error('synthetic studies require 12–360 angles')
                theta = np.linspace(0, 180, a.angles, endpoint=False)
                if a.regularization_study:
                    phantoms = {name: (chord_data(theta, disks=disks), phantom(disks=disks))
                                for name, disks in STUDY_PHANTOMS.items()}
                    path, report = run_regularization_study(theta, phantoms, MU)
                else:
                    if a.seed < 0:
                        p.error('the sweep requires a nonnegative seed')
                    path, report = run_spectral_sweep(theta, chord_data(theta), phantom(), MU, seed=a.seed)
                report = {key: value for key, value in report.items()
                          if key not in ('trials', 'development_trials', 'holdout_trials')}
        except (OSError, TypeError, ValueError) as error:
            p.error(str(error))
        print(path)
        print(json.dumps(report, indent=2))
    elif a.calibrate_projections is not None:
        if a.validate or a.demo or a.glass_benchmark:
            p.error('--calibrate-projections must run separately from the benchmark modes')
        try:
            path, report = run_projection_calibration(a.calibrate_projections)
        except (OSError, ValueError) as error:
            p.error(str(error))
        print(path)
        print(json.dumps(report, indent=2))
    elif a.glass_benchmark:
        if a.validate or a.demo:
            p.error('--glass-benchmark must run separately from --validate and --demo')
        path, report = run_glass_benchmark()
        print(path)
        print(json.dumps(report, indent=2))
    elif a.validate:
        v=validate();print(json.dumps(v,indent=2));sys.exit(0 if v['passed'] else 1)
    elif a.demo:
        f,m=run(a.angles,a.photons,a.seed);print(f);print(json.dumps(m,indent=2))
    else:gui()
