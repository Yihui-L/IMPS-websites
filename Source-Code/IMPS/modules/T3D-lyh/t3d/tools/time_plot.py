import os
import numpy as np
import matplotlib.pyplot as plt

from t3d.tools.profile_plot import plotter


def time_trace(infile,
               skip_Newton_iterations=True):

    # load data
    data = plotter()
    data.read_output(infile)
    rows = data.t_step_idx_converged if skip_Newton_iterations else np.arange(data.N)
    x = data.time[rows] if skip_Newton_iterations else rows
    fig, axs = plt.subplots(5, 2, figsize=(12, 9), sharex=True)

    def trace(axis, values, name):
        axis.plot(x, np.asarray(values)[rows], label=name)

    # Reuse the same source definitions as the solver diagnostics. Use the same
    # independent species for both the inventory and the integrated rate.
    tau_p = np.divide(data.particle_inventory, data.particle_rate,
                      out=np.full(data.N, np.nan), where=data.particle_rate > 0)
    n0 = data.n[:, 0]*1e20
    trace(axs[0, 0], data.Palpha_int_MW, 'deposited alpha [MW]')
    trace(axs[0, 0], data.Sp_aux_int_MW_tot, 'auxiliary [MW]')
    trace(axs[0, 0], -data.Sp_int_MW_e['rad'], 'radiation loss [MW]')
    trace(axs[0, 1], data.t_rms, 'RMS')
    trace(axs[1, 0], data.Wtot_MJ, 'stored energy [MJ]')
    trace(axs[1, 1], data.N_tot_SI20, 'particles')
    trace(axs[2, 0], data.Qfus, 'fusion gain')
    trace(axs[2, 1], data.tauE, 'energy confinement [s]')
    trace(axs[2, 1], tau_p, 'evolved inventory / net source [s]')
    trace(axs[3, 0], n0*data.tauE, 'n₀ τE [s/m³]')
    trace(axs[3, 1], n0*data.Ti[:, 0]*data.tauE, 'n₀ Ti₀ τE [keV s/m³]')
    trace(axs[4, 0], data.beta_vol, 'volume-averaged beta')
    trace(axs[4, 1], data.n_sudo, 'Sudo limit [10²⁰/m³]')
    trace(axs[4, 1], n0/1e20, 'core density [10²⁰/m³]')
    for axis in axs.flat:
        axis.legend(loc='best', fontsize=8)
    for axis in axs[-1]:
        axis.set_xlabel('time [s]' if skip_Newton_iterations else 'record index')
    fig.suptitle(str(infile))
    fig.tight_layout()
    return fig


def main():

    import argparse

    description = "This program creates time trace plots of various parameters of interest"
    parser = argparse.ArgumentParser(description=description,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("infiles",
                        nargs="+",
                        help="Specify T3D output file(s)")
    parser.add_argument("-s", "--save",
                        help="Save plots to file rather than interactive display",
                        action="store_true")
    parser.add_argument("-o", "--outdir",
                        help="Specifies an output directory",
                        default="plot-t")
    parser.add_argument("-n", "--skip-newton-iterations",
                        help="Skip Newton iterations",
                        action="store_true")

    args = parser.parse_args()

    for fin in args.infiles:
        time_trace(fin, args.skip_newton_iterations)

        if args.save:
            if not os.path.exists(args.outdir):
                os.mkdir(args.outdir)

            filename = os.path.splitext(os.path.basename(os.path.normpath(fin)))[0].removesuffix('.log')
            out = os.path.join(args.outdir, f"plot-t_{filename}.png")
            plt.savefig(out)
            print(f"  saved {out}")
            plt.close()

    if not args.save:
        plt.show()


if __name__ == "__main__":
    main()
