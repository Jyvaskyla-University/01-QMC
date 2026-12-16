"""qmcflow: set up, run and analyse the methane-water FN-DMC benchmark with QMCPACK.

Pure standard library, written to run on Python 3.6 (the system Python of CentOS 7).
Modules, in the order you would read them:

    config    study settings (config.ini) + cluster profile (clusters/<name>.ini)
    schemes   LA / TM / DLA / DTM  ->  QMCPACK input switches
    render    @@PLACEHOLDER@@ template filling that refuses to leave holes behind
    runs      create run directories + Slurm scripts, submit them
    analysis  qmca parsing, optimised-wavefunction selection, results table
    fitting   tau -> 0 extrapolation of the interaction energy
    reference numbers from the paper to compare against
"""
