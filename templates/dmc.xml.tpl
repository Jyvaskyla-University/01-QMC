<?xml version="1.0"?>
<!--
  VMC -> short DMC at a larger time step -> production DMC.   Batched drivers, QMCPACK 4.x.
  system @@SYS@@ | scheme @@SCHEME@@ (DLA=@@DLA@@, nonlocalmoves=@@TMOVE@@) | tau = @@TAU@@
  Series: s000 = VMC, s001 = intermediate DMC (tau = @@PRE_TAU@@), s002 = production DMC.
  @@WFN@@ is filled in by `qmcflow pickwf` once the optimisation has finished.
-->
<simulation>
  <project id="dmc" series="0">
    <parameter name="driver_version">batch</parameter>
    <!-- clean stop at the end of a block before the Slurm limit, so the statistics gathered so far are kept (QMCPACK manual: Time limits) -->
    <parameter name="max_seconds">@@MAX_SECONDS@@</parameter>
  </project>

  <!-- explicit seed; replica k of the same run uses offset k x (ranks x (threads+2)) so random streams never overlap.
       Without it QMCPACK seeds from the clock (second resolution): jobs starting in the same second would be identical. -->
  <random seed="@@SEED@@"/>

  <include href="@@SYS@@.structure.xml"/>
  <include href="@@WFN@@"/>

  <hamiltonian name="h0" type="generic" target="e">
    <pairpot name="ElecElec" type="coulomb" source="e" target="e" physical="true"/>
    <pairpot name="IonIon" type="coulomb" source="ion0" target="ion0"/>
    <pairpot name="PseudoPot" type="pseudo" source="ion0" wavefunction="psi0" format="xml" DLA="@@DLA@@">
@@PSEUDO@@
    </pairpot>
  </hamiltonian>

  <!-- s000: VMC generates the starting population -->
  <qmc method="vmc" move="pbyp" checkpoint="-1">
    <estimator name="LocalEnergy" hdf5="no"/>
    <parameter name="total_walkers">@@WALKERS@@</parameter>
    <parameter name="warmupsteps">@@VMC_WARMUP@@</parameter>
    <parameter name="blocks">10</parameter>
    <parameter name="steps">10</parameter>
    <parameter name="substeps">5</parameter>
    <parameter name="timestep">0.3</parameter>
    <parameter name="usedrift">yes</parameter>
  </qmc>

  <!-- s001: walk the population down the VMC->DMC transient with a larger time step -->
  <qmc method="dmc" move="pbyp" checkpoint="-1">
    <estimator name="LocalEnergy" hdf5="no"/>
    <parameter name="total_walkers">@@WALKERS@@</parameter>
    <parameter name="timestep">@@PRE_TAU@@</parameter>
    <parameter name="warmupsteps">@@PRE_STEPS@@</parameter>
    <parameter name="blocks">@@PRE_BLOCKS@@</parameter>
    <parameter name="steps">@@PRE_STEPS@@</parameter>
    <parameter name="nonlocalmoves">@@TMOVE@@</parameter>
    <parameter name="branching_cutoff_scheme">@@BRANCHING@@</parameter>
  </qmc>

  <!-- s002: production (discard @@EQUIL_BLOCKS@@ blocks when analysing).  target_walkers pins the population-control
       target; without it the target would be whatever population the previous section ended with. -->
  <qmc method="dmc" move="pbyp" checkpoint="-1">
    <estimator name="LocalEnergy" hdf5="no"/>
    <parameter name="target_walkers">@@WALKERS@@</parameter>
    <parameter name="timestep">@@TAU@@</parameter>
    <parameter name="warmupsteps">@@STEPS@@</parameter>
    <parameter name="blocks">@@BLOCKS@@</parameter>
    <parameter name="steps">@@STEPS@@</parameter>
    <parameter name="nonlocalmoves">@@TMOVE@@</parameter>
    <parameter name="branching_cutoff_scheme">@@BRANCHING@@</parameter>
  </qmc>
</simulation>
