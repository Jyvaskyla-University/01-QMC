Shared inputs, linked into every run directory.
  H.ccECP.xml C.ccECP.xml O.ccECP.xml   ccECP in QMCPACK XML format (identical to the files in the paper's repository,
                                        Codes_Data/pseudopotentials)
  <system>.h5, .structure.xml, .wfj.xml  written by prepare_orbitals.py / convert4qmc
  <system>.wf.xml                        written by `python3 -m qmcflow prepwf` (determinant + J1/J2/J3)
