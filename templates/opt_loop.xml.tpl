  <!-- @@LABEL@@ -->
  <loop max="@@ITER@@">
    <qmc method="linear" move="pbyp" checkpoint="-1">
      <estimator name="LocalEnergy" hdf5="no"/>
      <parameter name="total_walkers">@@OPT_WALKERS@@</parameter>
      <parameter name="warmupsteps">@@OPT_WARMUP@@</parameter>
      <parameter name="blocks">@@OPT_BLOCKS@@</parameter>
      <parameter name="steps">1</parameter>
      <parameter name="substeps">@@OPT_SUBSTEPS@@</parameter>
      <parameter name="timestep">@@OPT_TIMESTEP@@</parameter>
      <parameter name="usedrift">no</parameter>
      <parameter name="samples">@@OPT_SAMPLES@@</parameter>
      <parameter name="MinMethod">OneShiftOnly</parameter>
      <parameter name="minwalkers">@@MINW@@</parameter>@@SUBSET_LINE@@
    </qmc>
  </loop>
