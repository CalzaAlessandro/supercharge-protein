"""Selected-engine restrained minimization, always serial and never MD."""
import logging
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import numpy as np

from ._hashing import sha256_file as _sha_file

LOG = logging.getLogger(__name__)


def amber_executable(engine='amber', executable=None):
    choices=[executable] if executable else ['sander','pmemd'] if engine=='amber' else [engine]
    for name in choices:
        found=shutil.which(str(name))
        if not found:
            amber_home=os.environ.get('AMBERHOME','').strip()
            if not amber_home:
                continue
            found=str(Path(amber_home)/'bin'/str(name))
            if not Path(found).is_file() or not os.access(found,os.X_OK):continue
        basename=Path(found).name.lower()
        if 'mpi' in basename or 'cuda' in basename or basename not in {'sander','pmemd'}:
            raise ValueError('The portable Amber minimizer requires serial sander or pmemd')
        return str(Path(found).resolve())
    raise RuntimeError('Serial Amber sander/pmemd was not found; select --engine openmm or provide --engine-executable')


def fastest_platform():
    """First OpenMM platform that can actually open a context: CUDA, OpenCL, else CPU."""
    from openmm import Context,Platform,System,VerletIntegrator
    available={Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())}
    for name in ('CUDA','OpenCL'):
        if name not in available:continue
        system=System();system.addParticle(1.)
        try:context=Context(system,VerletIntegrator(.001),Platform.getPlatformByName(name))
        except Exception:continue  # Driver or device problems: OpenMM raises a bare Exception.
        del context
        return name
    return 'CPU'


def group_restraints(indices, weight):
    indices=sorted(set(int(i) for i in indices))
    if not indices or indices[0]<0 or not math.isfinite(weight) or weight<=0:raise ValueError('Invalid restraint group')
    ranges=[]
    for index in indices:
        if ranges and index+1==ranges[-1][1]+1:ranges[-1][1]=index+1
        else:ranges.append([index+1,index+1])
    lines=['Native backbone and disulfide atoms',f'{weight:.12g}']
    for offset in range(0,len(ranges),5):
        lines.append('ATOM '+' '.join(str(i) for pair in ranges[offset:offset+5] for i in pair))
    return '\n'.join(lines+['END','END'])+'\n'


def amber_input(indices, *,restraint,tolerance,max_iterations):
    # Both Amber DRMS and OpenMM LocalEnergyMinimizer use component RMS; public tolerance is vector-norm RMS.
    drms=tolerance/math.sqrt(3)
    use_restraints=bool(indices) and restraint>0
    if not use_restraints:
        return (f'Protein unrestrained minimization only\n&cntrl\n imin=1,ntx=1,irest=0,ntb=0,igb=8,saltcon=0.0,\n'
                f' cut=9999.,maxcyc={max_iterations},ncyc={min(500,max_iterations//2)},ntmin=1,drms={drms:.12g},\n'
                f' ntr=0,ntpr=100,ntxo=1,\n/\n')
    return (f'Protein restrained minimization only\n&cntrl\n imin=1,ntx=1,irest=0,ntb=0,igb=8,saltcon=0.0,\n'
            f' cut=9999.,maxcyc={max_iterations},ncyc={min(500,max_iterations//2)},ntmin=1,drms={drms:.12g},\n'
            f" ntr=1,restraintmask='',ntpr=100,ntxo=1,\n/\n"+group_restraints(indices,restraint))


def parse_amber_minimum(text,tolerance):
    complete='Total wall time:' in text or ('TIMINGS' in text and re.search(r'Run\s+done\s+at',text))
    if 'FINAL RESULTS' not in text or not complete:
        raise RuntimeError('Amber minimization did not finish; inspect min.out')
    tail=text.rsplit('FINAL RESULTS',1)[1]
    match=re.search(r'(?m)^\s*(\d+)\s+([-+\w.]+)\s+([-+\w.]+)\s+([-+\w.]+)\s+\S+\s+\d+',tail)
    if not match:raise RuntimeError('Missing final Amber energy/gradient')
    values=[float(v.replace('D','E')) for v in match.groups()[1:]]
    if not np.isfinite(values).all() or values[1]*math.sqrt(3)>tolerance*1.05:
        raise RuntimeError('Amber minimization has a nonfinite or unconverged final gradient')
    return dict(steps=int(match.group(1)),energy_kcal_mol=values[0],
                component_RMS_force_kcal_mol_A=values[1],RMS_force_kcal_mol_A=values[1]*math.sqrt(3),
                target_RMS_force=tolerance)


def minimize(structure,folder,*,force_field='ff14SB',engine='openmm',executable=None,
             directory=None,reference_positions=None,restraint_kcal_A2=10.,
             tolerance_kcal_A=.1,max_iterations=20000,platform='CPU',threads=1,names=None,
             restraint_indices=None,mode=None,extra_folder=None,mixed_folder=None):
    from .modes import infer_mode_from_library
    from .parameter_assignment import parameterize
    from .topology import inspect_structure
    resolved_mode=infer_mode_from_library(folder) if mode is None else mode
    if engine=='openmm':
        from openmm import Context,VerletIntegrator,CustomExternalForce,LocalEnergyMinimizer,Platform,unit
        typed,system=parameterize(structure,folder,force_field=force_field,implicit=True,names=names,mode=resolved_mode,extra_folder=extra_folder,mixed_folder=mixed_folder)
        if restraint_indices is None:
            info=inspect_structure(typed,mode=resolved_mode)
            coords=info.coordinates
            atom_count=len(info.atoms)
            raw_indices=info.protected_atoms
        else:
            coords=np.asarray(typed.coordinates,float)
            atom_count=len(typed.atoms)
            raw_indices=restraint_indices
        indices=tuple(sorted(set(int(i) for i in raw_indices)))
        if indices and (indices[0]<0 or indices[-1]>=atom_count):raise ValueError('Invalid restraint indices')
        effective_restraint=float(restraint_kcal_A2) if indices else 0.0
        if indices and effective_restraint>0:
            ref=np.asarray(reference_positions if reference_positions is not None else coords,float)
            if ref.shape!=coords.shape or not np.isfinite(ref).all():raise ValueError('Invalid reference coordinates')
            restraint=CustomExternalForce('k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
            restraint.addGlobalParameter('k',effective_restraint*418.4)
            for name in ('x0','y0','z0'):restraint.addPerParticleParameter(name)
            for i in indices:restraint.addParticle(i,(ref[i]/10).tolist())
            system.addForce(restraint)
        openmm_tol=(tolerance_kcal_A/math.sqrt(3.0))*41.84*unit.kilojoules_per_mole/unit.nanometer
        limit=tolerance_kcal_A*1.05
        def _eval_state(context):
            state=context.getState(getPositions=True,getEnergy=True,getForces=True)
            pos_qty=state.getPositions(asNumpy=True)
            pos_nm=np.asarray(pos_qty.value_in_unit(unit.nanometer),dtype=float)
            xyz=pos_nm*10.0
            forces_kj=np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole/unit.nanometer),dtype=float)
            forces=forces_kj/41.84
            rms=float(np.sqrt(np.mean(np.sum(forces*forces,axis=1))))
            energy=float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
            return pos_nm,xyz,forces_kj,rms,energy,pos_qty

        def _run_openmm(plat_name,props,init_pos,bridge_steps=()):
            integrator=VerletIntegrator(.001*unit.picoseconds)
            context=Context(system,integrator,Platform.getPlatformByName(plat_name),props)
            try:
                context.setPositions(init_pos)
                LocalEnergyMinimizer.minimize(context,openmm_tol,max_iterations)
                pos_nm,xyz,forces_kj,rms,energy,pos_qty=_eval_state(context)
                best=(xyz,rms,energy,pos_qty)
                for step_nm in bridge_steps:
                    if not np.isfinite(xyz).all() or not np.isfinite([rms,energy]).all() or rms<=limit:
                        break
                    # Pure steepest-descent nudge (no dynamics) to step off GBn2 step discontinuities.
                    cur_step=step_nm
                    cur_pos,cur_f=pos_nm,forces_kj
                    for _ in range(10):
                        fmax=float(np.linalg.norm(cur_f,axis=1).max())
                        if not np.isfinite(fmax) or fmax<=0.0:
                            break
                        cand_pos=cur_pos+(cur_step/fmax)*cur_f
                        context.setPositions(cand_pos)
                        cpos,cxyz,cf,crms,ce,cqty=_eval_state(context)
                        if not np.isfinite(cxyz).all() or not np.isfinite([crms,ce]).all() or ce>best[2]+50.0:
                            context.setPositions(cur_pos)
                            cur_step*=0.5
                            if cur_step<1e-6:
                                break
                            continue
                        cur_pos,cur_f=cpos,cf
                        if crms<best[1]:
                            best=(cxyz,crms,ce,cqty)
                        if crms<=limit:
                            return cxyz,crms,ce,cqty
                    LocalEnergyMinimizer.minimize(context,openmm_tol,max_iterations)
                    pos_nm,xyz,forces_kj,rms,energy,pos_qty=_eval_state(context)
                    if np.isfinite(xyz).all() and np.isfinite([rms,energy]).all() and rms<best[1]:
                        best=(xyz,rms,energy,pos_qty)
                return best
            finally:
                del context,integrator

        properties={'Threads':str(threads)} if platform=='CPU' else {}
        primary_bridge=(0.001,0.0005,0.0002) if max_iterations>=50 else ()
        xyz,rms,energy,pos_qty=_run_openmm(platform,properties,coords*unit.angstrom,bridge_steps=primary_bridge)
        polish_platform=None
        if np.isfinite(xyz).all() and np.isfinite([rms,energy]).all() and rms>limit and max_iterations>=50 and platform in {'OpenCL','CUDA'}:
            polish_bridge=(0.001,0.0005)
            try:
                xyz2,rms2,energy2,pos2=_run_openmm(platform,{'Precision':'double'},pos_qty,bridge_steps=polish_bridge)
                if np.isfinite(xyz2).all() and np.isfinite([rms2,energy2]).all() and rms2<rms:
                    xyz,rms,energy,pos_qty=xyz2,rms2,energy2,pos2
                    polish_platform=f'{platform}:double'
            except Exception:
                pass
            if rms>limit:
                cpu_threads=max(int(threads),min(8,os.cpu_count() or 1))
                LOG.info('OpenMM %s stopped at RMS force %.4g kcal/(mol A); finishing minimization on CPU (%d threads)',platform,rms,cpu_threads)
                xyz2,rms2,energy2,pos2=_run_openmm('CPU',{'Threads':str(cpu_threads)},pos_qty,bridge_steps=polish_bridge)
                if np.isfinite(xyz2).all() and np.isfinite([rms2,energy2]).all() and rms2<rms:
                    xyz,rms,energy,pos_qty=xyz2,rms2,energy2,pos2
                    polish_platform='CPU'
        if not np.isfinite(xyz).all() or not np.isfinite([rms,energy]).all() or rms>limit:
            raise RuntimeError(f'OpenMM minimization did not converge: RMS force {rms:.6g}')
        typed.coordinates=xyz
        # Never attach GB/restraint forces to a structure used by export code.
        typed,_=parameterize(typed,folder,force_field=force_field,names=names,mode=resolved_mode,extra_folder=extra_folder,mixed_folder=mixed_folder)
        record=dict(backend='OpenMM GBn2',force_field=force_field,implicit_salt_M=0.,platform=platform,threads=threads if platform=='CPU' else None,
            restraint_kcal_mol_A2=effective_restraint,restraint_atom_count=len(indices) if effective_restraint>0 else 0,RMS_force_kcal_mol_A=rms,
            target_RMS_force=tolerance_kcal_A,potential_energy_kJ_mol=energy)
        if polish_platform is not None:
            record['polish_platform']=polish_platform
        return typed,record
    import parmed
    from parmed.tools.actions import changeRadii
    from .catalog import find_any
    binary=amber_executable(engine,executable)
    if directory is None:raise ValueError('Amber minimization needs its own output directory')
    out=Path(directory);out.mkdir(parents=True,exist_ok=False)
    typed,_=parameterize(structure,folder,force_field=force_field,names=names,mode=resolved_mode,extra_folder=extra_folder,mixed_folder=mixed_folder)
    if restraint_indices is None:
        info=inspect_structure(typed,mode=resolved_mode)
        coords=info.coordinates
        atom_count=len(info.atoms)
        raw_indices=info.protected_atoms
    else:
        coords=np.asarray(typed.coordinates,float)
        atom_count=len(typed.atoms)
        raw_indices=restraint_indices
    indices=tuple(sorted(set(int(i) for i in raw_indices)))
    if indices and (indices[0]<0 or indices[-1]>=atom_count):raise ValueError('Invalid restraint indices')
    effective_restraint=float(restraint_kcal_A2) if indices else 0.0
    use_restraints=bool(indices) and effective_restraint>0
    ref=np.asarray(reference_positions if reference_positions is not None else coords,float)
    if ref.shape!=coords.shape or not np.isfinite(ref).all():raise ValueError('Invalid reference coordinates')
    from .amber_bundle import merge_bonded_types
    parm=parmed.amber.AmberParm.from_structure(typed)
    merge_bonded_types(parm)
    original_names=[r.name for r in parm.residues]
    # Amber GBn2 uses mbondi3; APBS continues to use the separately assigned mbondi2 radii.
    for residue in parm.residues:
        matches=find_any(residue.name)
        if matches:residue.name=matches[0][1]['parent']
    changeRadii(parm,'mbondi3').execute()
    for residue,name in zip(parm.residues,original_names):residue.name=name
    parm.save(str(out/'protein.parm7'),overwrite=False)
    parm.save(str(out/'input.rst7'),format='rst7',overwrite=False)
    if use_restraints:
        parm.coordinates=ref;parm.save(str(out/'reference.rst7'),format='rst7',overwrite=False)
    (out/'min.in').write_text(amber_input(indices,restraint=effective_restraint,
        tolerance=tolerance_kcal_A,max_iterations=max_iterations))
    from .dependencies import external_program_environment
    env=dict(external_program_environment(binary),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    amber_cmd=[binary,'-O','-i','min.in','-o','min.out','-p','protein.parm7','-c','input.rst7']
    if use_restraints:
        amber_cmd.extend(['-ref','reference.rst7'])
    amber_cmd.extend(['-r','min.rst7','-inf','min.mdinfo'])
    try:
        with (out/'engine.log').open('x') as log:
            result=subprocess.run(amber_cmd,
                cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=3600)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError('Amber minimization exceeded the one-hour limit; use --engine openmm') from exc
    if result.returncode:raise RuntimeError('Amber minimization failed; inspect '+str(out/'engine.log'))
    record=parse_amber_minimum((out/'min.out').read_text(),tolerance_kcal_A)
    xyz=np.asarray(parmed.load_file(str(out/'protein.parm7'),xyz=str(out/'min.rst7')).coordinates)
    if xyz.shape!=coords.shape or not np.isfinite(xyz).all():raise RuntimeError('Invalid Amber minimum coordinates')
    typed.coordinates=xyz
    typed,_=parameterize(typed,folder,force_field=force_field,names=names,mode=resolved_mode,extra_folder=extra_folder,mixed_folder=mixed_folder)
    record.update(backend='Amber GBn2',force_field=force_field,implicit_salt_M=0.,executable=binary,
        executable_sha256=_sha_file(binary),threads=1,
        restraint_atoms=list(indices),restraint_atom_count=len(indices) if use_restraints else 0,
        restraint_kcal_mol_A2=effective_restraint,
        radii='Amber GBn2 uses mbondi3; PB ranking uses separately assigned mbondi2')
    return typed,record
