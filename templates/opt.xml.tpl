<?xml version="1.0"?>
<!--
  Jastrow optimisation (batched VMC + linear method).  Filled in by `python3 -m qmcflow generate`.
  DLA="@@DLA@@": with DLA the pseudopotential is localised on the determinant only, so the optimal
  Jastrow differs; one optimisation is therefore run per (system, DLA yes/no), as in the authors' two scripts.
  Stage A optimises the one- and two-body parameters (@@J12_IDS@@) through variational_subset,
  stage B optimises all parameters including the three-body term, which starts from zero.
  Samples per iteration: @@OPT_SAMPLES@@  (= walkers x blocks, steps = 1)
-->
<simulation>
  <project id="opt" series="0">
    <parameter name="driver_version">batch</parameter>
  </project>

  <include href="@@SYS@@.structure.xml"/>
  <include href="@@SYS@@.wf.xml"/>

  <hamiltonian name="h0" type="generic" target="e">
    <pairpot name="ElecElec" type="coulomb" source="e" target="e" physical="true"/>
    <pairpot name="IonIon" type="coulomb" source="ion0" target="ion0"/>
    <pairpot name="PseudoPot" type="pseudo" source="ion0" wavefunction="psi0" format="xml" DLA="@@DLA@@">
@@PSEUDO@@
    </pairpot>
  </hamiltonian>

@@OPT_LOOPS@@
</simulation>
