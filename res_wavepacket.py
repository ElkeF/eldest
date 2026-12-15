#!/usr/bin/python3
# This script takes the projections of the total vibronic (resonance) state on all vibronic resonance states as input
# and yields the expanded nuclear wavefunctions as a function of R and t in these levels
# as well as the combined nuclear wavepackets and related quantites (populations, R expectation value) as output.
# Alexander Riegel, 2024-2026.

import argparse
from contextlib import contextmanager
import numpy as np
import pandas as pd
import os
from pathlib import Path
from pygnuplot import gnuplot   # Module is py-gnuplot
from scipy.integrate import romb, simpson, trapezoid
import subprocess
import sys
import warnings
warnings.filterwarnings(action='ignore', category=np.exceptions.ComplexWarning)

import in_out
import wellenfkt as wf

@contextmanager
def silence_print():
    with open(os.devnull, 'w') as dummyout:
        old_stdout = sys.stdout
        sys.stdout = dummyout
        try:
            yield
        finally:
            sys.stdout = old_stdout


# set up argument parser
parser = argparse.ArgumentParser(
        description='''This script calculates the wavepacket in the resonance state
        from the projections onto the vibronic resonance states
        that are the output of res_nuclear_dyn.py (in wp_res.dat).''',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog='Alexander V. Riegel, 2024.')
parser.add_argument('-w', '--wavepacket_infile', nargs='+', default=['wp_res.dat'],
                    help='File which contains the projections of the wavefunction on the vibronic resonance states.')
parser.add_argument('-s', '--settings_infile', default='photonucl.in',
                    help='File which includes the simulation settings, potential parameters etc.')
parser.add_argument('-R', '--r_lims', nargs=3, default=[5.8, 6.8, 7], metavar=('R_low', 'R_high', 'R_num_exp'),
                    help='Lower and upper limit for R (in a.u.) as well as exponent for number of points with num = 2**R_num_exp + 1.')
parser.add_argument('-t', '--time_lims', nargs=2, default=[-1.2, 100.], metavar=('t_low', 't_up'),
                    help='Iterable with lower and upper limit for time t (in fs).')
parser.add_argument('-l', '--lambda_indiv', default=False,
                    help='Write output files with populations also for individual vibrational resonance levels.')
args = parser.parse_args()


# read in potentials and set infile/outfile
infile_list = args.wavepacket_infile
settings = args.settings_infile

for infile in infile_list:
    if Path(infile).is_file():
        print('Input file for resonance-state projections:', infile)
    else:
        sys.exit('Input file for resonance-state projections "%s" does not exist.' % infile)

if Path(settings).is_file():
    print('Input file for simulation and potential settings:', settings)
else:
    sys.exit('Input file for simulation and potential settings "%s" does not exist.' % settings)

with open(os.devnull, 'w') as dummyfile, silence_print():
    (X_ICD, X_RICD, _, _, N_res,
     _, _, _, _, _, _, _,
     _, _, _, _, _, _,
     _, _, _, _, _, _, _, _, _,
     _, _, _, Ep_step_eV, _, _, Ep_min_eV, Ep_max_eV,
     _, _, _, _, _, _, _, _,
     mass1, mass2, _, _,
     _, _, _, _,
     De_list, alpha_list, Req_list, _,
     _, _, _, _, _
     ) = in_out.read_input(settings, dummyfile)

if len(infile_list) == N_res:
    print('Number of electronic resonance states: N_res =', N_res)
else:
    sys.exit(f'Number of input files for resonance-state projections, {len(infile_list)}, does not equal number of electronic resonance states, {N_res}.')


# prepare array with R values and set time limits
R_low, R_high, R_num_exp = [float(num) for num in args.r_lims]
if (R_num_exp.is_integer() and R_num_exp > 0):
    R_len = 2**int(R_num_exp) + 1
else:
    sys.exit('R_num_exp must be positive integer.')

R_arr = np.linspace(R_low, R_high, R_len)

t_low, t_high = [float(num) for num in args.time_lims]

# choose E_p value
if X_ICD:   # Use centre E_p value
    num_p = int(((Ep_max_eV-Ep_min_eV)//Ep_step_eV)/2)
elif X_RICD:
    num_p = int(0)


##########
#
# Theory / nomenclature:
#
###
#
# TLDR:
# In this framework, it is reasonable to define and compute (quantities to the left are sums of quantities to the right):
# - Nuclear wavepacket for each elec state [Chi_res(R,t)] and each vibrational state [{c_res,n(t) chi_res,n(R)}]; sum of moduli squared [sum_res |Chi_res(R,t)|^2] in lieu of true total nuclear wavepacket
# - Population for the total resonance state [P(t)], each elec state [P_res(t)] and each vibrational state [p_res,n(t)]
# - Distance expectation value only for the total resonance state [<R(t)> via the different <Chi_res(t)|R|Chi_res(t)>]
#
###
#
# Be R the only nuclear degree of freedom (internuclear distance).
# For every nuclear quantum state |a(t)> = int dR |R><R|a(t)> =: int dR a(R,t) |R>
# with the wavefunction a(R,t) := <R|a(t)>.
# Hence (with operator O diagonal in R): <a(t)|O|b(t)> = int dR a*(R,t) O(R) b(R,t).
#
# Let there be N_res electronic resonance states |res>
# each with N_res,n bound vibrational states |chi_res,n> (vibrational quantum number n or lambda).
# Orthonormality: <res|res'> = delta_{res,res'}   and   <chi_res,n|chi_res,n'> = delta_{n,n'}.
#
# Total resonance state |Psi(t)> = sum_res^{N_res} sum_n^{N_res,n} c_res,n(t) |res> |chi_res,n> =: sum_res^{N_res} |res> |Chi_res(t)>
# with the combined nuclear state for each elec state, |Chi_res(t)> := sum_n^{N_res,n} c_res,n(t) |chi_res,n> ,
# which corresponds to the combined ***nuclear wavepacket*** for the elec state, Chi_res(R,t) = sum_n c_res,n(t) chi_res,n(R).
#
# The coefficients are c_res,n(t) = <chi_res,n|<res|Psi(t)> , i.e. the calculated trs amplitudes.
# ( It does not matter whether the total resonance state or the total state including final states is used, due to <res|E'> = 0. )
#
# Total ***population*** of resonance state: P(t) := <Psi(t)|Psi(t)> = sum_res <Chi_res(t)|Chi_res(t)> =: sum_res P_res(t)
# with the combined population for each elec state, P_res(t) := <Chi_res(t)|Chi_res(t)> = sum_n |c_res,n(t)|^2 =: sum_n p_res,n(t) ,
# and the population for each vibrational state, p_res,n(t) := |c_res,n(t)|^2 ,
# so P(t) = sum_res sum_n p_res,n(t)   due to orthogonality.
#
# Total ***R expectation value*** of resonance state <R(t)> := <Psi(t)|R|Psi(t)> / <Psi(t)|Psi(t)> = <Psi(t)|R|Psi(t)> / P(t)
# ( can be readily generalized for any purely nuclear operator O(R) ).
# Elec orthogonality yields <R(t)> = sum_res <Chi_res(t)|R|Chi_res(t)> / P(t) =: sum_res <<R(t)>>_res / P(t)
# ( notation <<x>> to indicate that it is not a real expectation value, because the population denominator is missing )
# with <<R(t)>>_res := <Chi_res(t)|R|Chi_res(t)> = int dR R |Chi_res(R,t)|^2.
# ( Note that in general <<R(t)>>_res != sum_n p_res,n(t) <<R>>_res,n ,
# because in general <chi_res,n|R|chi_res,n'> != delta_{n,n'} <chi_res,n|R|chi_res,n> =: delta_{n,n'} <<R>>_res,n. )
#
##########


Chisq_list = []         # Will store the absolute squared of the combined wavepacket, |Chi_res(R,t)|^2, for each electronic resonance state
pop_list = []           # Will store the combined population P_res(t) for each electronic resonance state
pseudoexpect_list = []  # Will store the pseudo-expectation values <<R(t)>>_res := <Chi_res(t)|R|Chi_res(t)> for each elec res state

for res in range(N_res):
    pop_list_res = []           # Will store the populations p_res,n(t) for each vibrational state of |res>

    # Set in- and outfile, read infile
    infile  = infile_list[res]
    outfile = f'wf_{infile}'
    with open(infile,'r') as f:
        raw_data = pd.read_csv(f, header=None, sep=r'\s+', engine='python')     # n, E_p, t, c_res,n(t) [= projexn on eigenstate = trs ampl]

    # Select only rows with chosen E_p value, then drop E_p column and renumber columns
    Ep_eV = raw_data[1].iloc[num_p]
    if res == 0:
        print(f'num_p = {num_p} <=> E_p = {Ep_eV:>8.5f} eV')
    data = raw_data.loc[raw_data[1] == Ep_eV].reset_index(drop=True)
    data = data.drop(1,axis=1)
    data.columns = range(data.columns.size)

    # Morse potential
    red_mass = wf.red_mass_au(mass1,mass2)
    lambda_param_res = np.sqrt(2*red_mass*De_list[res]) / alpha_list[res]
    N_lambda = int(lambda_param_res - 0.5) + 1

    # Sort input by time and quantum number, repeat each line R_len times (each t and lambda evaluated at each R)
    data[2] = data[2].astype(complex)                       # n, t, c_res,n(t)
    N_t = len(data[0])//N_lambda                            # Number of time points (same for each n)
    mata = data.sort_values([0,1]).reset_index(drop=True)   # n, t, c_res,n(t) (sorted by n and t)
    sata = mata.loc[data.index.repeat(R_len)]
    sata[3] = np.tile(R_arr, len(data[0]))                  # n, t, c_res,n(t), R

    # At each point, multiply the WF of the vibrational state [chi_res,n(R)] with the projection of the total state on it [c_res,n(t)]
    sata[4] = complex(0)
    for n in range(N_lambda):
        s_down, s_up = n*N_t, (n+1)*N_t-1     # select block with the current quantum number n
        sata.loc[s_down:s_up,4] = sata.loc[s_down:s_up,2] * wf.psi_n(sata.loc[s_down:s_up,3], int(data[0][n]), alpha_list[res], Req_list[res], red_mass, De_list[res])  # n, t, c_res,n(t), R, {c_res,n(t) chi_res,n(R)}
    step_width = len(sata[0])//N_lambda

    # Prepare an additional block for the combined wavepacket for elec resonance state, indicate by quantum number -1
    fata = pd.concat((sata, sata[sata[0] == 0].set_index(sata[sata[0] == 0].index + sata.index[-1] + 1)))
    fata.loc[len(data[0]):,0] = -1      # Again: n, t, c_res,n(t), R, {c_res,n(t) chi_res,n(R)}

    # Add up the contributions at each R,t point to the whole resonance wavepacket at this point
    aata = np.array(fata[[3,1,0,4]])    # R, t, n, {c_res,n(t) chi_res,n(R)}
    with np.nditer(np.arange(step_width)) as it:
        for x in it:
            aata[N_lambda*step_width + x][3] = sum(aata[n*step_width + x][3] for n in range(N_lambda))  # R, t, n, {c_res,n(t) chi_res,n(R)} and Chi_res(R,t) = sum_n {c_res,n(t) chi_res,n(R)}

    # Write out the array
    pata = abs(aata[:,3])**2             # |c_res,n(t) chi_res,n(R)|^2 and |Chi_res(R,t)|^2
    oata = np.column_stack((aata[:,:3].astype(float), pata))  # R, t, n, |c_res,n(t) chi_res,n(R)|^2 and |Chi_res(R,t)|^2
    np.savetxt(outfile, oata, delimiter='   ', fmt=['%10.7f', '% .7e', '% i', '% .15e'])


    ##########

    # Extract combined wavepacket for the elec res state, restructure the file for pm3d and calc population & R expectation value
    outfile_pm3d=f'pm3d_{outfile}'
    eata = oata[-step_width:]       # R, t, 'n' = -1, |Chi_res(R,t)|^2
    Chisq_list.append(eata)  # Chisq_list[res] = R, t, 'n' = -1, |Chi_res(R,t)|^2
    np.savetxt(outfile_pm3d, eata, delimiter='   ', fmt=['%10.7f', '% .7e', '% i', '% .15e'])
    subprocess.call(['sed', '-i', f'/^[[:space:]]*{R_high:.7f}/G', outfile_pm3d])

    # Sub-populations p_res,n(t)
    z = mata[2].to_numpy()
    mata[3] = z.real**2 + z.imag**2     # n, t, c_res,n(t), p_res,n(t) = |c_res,n(t)|^2
    if args.lambda_indiv.strip().lower() in ['true', '1', 't', 'y', 'yes']:
        print('args.lambda_indiv =', type(args.lambda_indiv))
        for n in range(N_lambda):
            popfile_sub=f'pop_{n}_{infile}'
            np.savetxt(popfile_sub, mata.iloc[n*N_t:(n+1)*N_t, [1,3]], delimiter='   ', fmt=['% .7e', '% .15e'])

    # Combined population P_res(t) for current elec res state
    popfile=f'pop_{infile}'
    pop = pd.DataFrame({
        0: mata.iloc[:N_t,1],
        1: mata[3].to_numpy().reshape(N_lambda,N_t).sum(axis=0)})   # t, P_res(t) = sum_n p_res,n(t)
    pop_list.append(pop)
    np.savetxt(popfile, pop, delimiter='   ', fmt=['% .7e', '% .15e'])

    # R-pseudo-expectation value <<R(t)>>_res := <Chi_res(t)|R|Chi_res(t)> 
    expect = pd.DataFrame({
        0: mata.iloc[:N_t,1],
        1: simpson(R_arr * eata.reshape(N_t, len(R_arr), 4)[:,:,3], dx=R_arr[1]-R_arr[0]) })    # t, <<R(t)>>_res = Int dR R |Chi_res(R,t)|^2
    pseudoexpect_list.append(expect)


    # Plot to eps
    g = gnuplot.Gnuplot()
    g.set(terminal = "postscript enhanced color size 30cm,15cm font 'Helvetica,26' lw 4",
        output = f"'gp_{outfile.rpartition('.')[0]}.eps'",
        bmargin = "0.5",
        lmargin = "5.0",
        rmargin = "-5.0",
        cbtics = "font ',20'",
        xlabel = "'R (a.u.)'",
        ylabel = "'t (fs)'",
        zlabel = "'P (a.u.)'",
        xrange = f"[{R_low}:{R_high}]",
        yrange = f"[{t_low}:{t_high}]",
        key = None,
        view = "map",
        size = "ratio 0.5 0.8,1")
    g.splot(f"'{outfile_pm3d}' u 1:(1e15*$2):4 w pm3d")

##########

# For the total resonance state |Psi(t)> = sum_res^{N_res} |res> |Chi_res(t)>
pop_total = pd.DataFrame({
    0: pop_list[0][0],
    1: sum(pop[1] for pop in pop_list) })      # t, P(t) = sum_res P_res(t)

expect_total = pd.DataFrame({
    0: pseudoexpect_list[0][0],
    1: sum(expect[1] for expect in pseudoexpect_list) / pop_total[1] })   # t, <R(t)> = sum_res <Chi_res(t)|R|Chi_res(t)> / P(t)
np.savetxt('expect-R_wp_res_total.dat', expect_total.iloc[1:], delimiter='   ', fmt=['% .7e', '% .15e'])    # skip first line bc nan entry

if N_res > 1:
    np.savetxt('pop_wp_res_total.dat', pop_total, delimiter='   ', fmt=['% .7e', '% .15e'])

    Chisq_total = np.copy(Chisq_list[0])
    Chisq_total[:,3] = sum(Chisq[:,3] for Chisq in Chisq_list)   # R, t, 'n' = -1, sum_res |Chi_res(R,t)|^2
    np.savetxt('wf_wp_res_total.dat', Chisq_total, delimiter='   ', fmt=['%10.7f', '% .7e', '% i', '% .15e'])
    with open('pm3d_wf_wp_res_total.dat','w') as pmout:
        subprocess.call(['sed', f'/^[[:space:]]*{R_high:.7f}/G', 'wf_wp_res_total.dat'], stdout=pmout)

    g = gnuplot.Gnuplot()
    g.set(terminal = "postscript enhanced color size 30cm,15cm font 'Helvetica,26' lw 4",
        output = "'gp_wf_wp_res_total.eps'",
        bmargin = "0.5",
        lmargin = "5.0",
        rmargin = "-5.0",
        cbtics = "font ',20'",
        xlabel = "'R (a.u.)'",
        ylabel = "'t (fs)'",
        zlabel = "'P (a.u.)'",
        xrange = f"[{R_low}:{R_high}]",
        yrange = f"[{t_low}:{t_high}]",
        key = None,
        view = "map",
        size = "ratio 0.5 0.8,1")
    g.splot("'pm3d_wf_wp_res_total.dat' u 1:(1e15*$2):4 w pm3d")

    infile_list.append('wp_res_total.dat')

print('### Manually perform the following command: ###\nfor f in {}; do ps2pdf "gp_wf_"$f".eps" "gp_uncropped_"$f".pdf"; pdfcrop "gp_uncropped_"$f".pdf" "wavefunction_"$f"_combined.pdf" >/dev/null || continue; rm "gp_wf_"$f".eps" "gp_uncropped_"$f".pdf"; done\n######'.format(
    ' '.join(f"'{file.rpartition('.')[0]}'" for file in infile_list)
))
