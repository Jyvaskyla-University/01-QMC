"""Build the trial wavefunction: converter determinant + the Jastrow factors used in the paper's QMCPACK runs.

The converter (`convert4qmc -orbitals`) writes <sys>.wfj.xml with a one- and a two-body B-spline Jastrow
(size 10, rcut 10) and no three-body term.  The authors' QMCPACK runs (Nexus script in their repository:
J1_rcut = 6.0, J2_rcut = 8.0; Nexus defaults: B-spline size 8, polynomial J3 with esize = isize = 3,
rcut 4.0) optimised 1+2-body first and then added the 3-body term.  We reproduce that in ONE QMCPACK run:
this module writes <sys>.wf.xml containing all three Jastrows (J3 starting from zero), and the optimisation
template then uses `variational_subset` (QMCPACK manual, 'Variational parameter selection': "optimizing
subsets of parameters in stages in a single QMCPACK run") to optimise J1+J2 first and everything afterwards.

XML schema follows QMCGaussianParserBase::createJ1/J2/J3 of QMCPACK 4.4.0 (parameter ids: eH, eC, eO ...;
uu, ud; uuH, udH ...).
"""
import xml.etree.ElementTree as ET

JASTROW_TYPES = ("One-Body", "Two-Body", "eeI")


def _indent(elem, level=0):
    """Pretty-print helper (ET.indent only exists in Python >= 3.9)."""
    pad = "\n" + level * "  "
    if len(elem):
        if not (elem.text and elem.text.strip()):
            elem.text = pad + "  "
        for child in elem:
            _indent(child, level + 1)
        if not (child.tail and child.tail.strip()):
            child.tail = pad
    if level and not (elem.tail and elem.tail.strip()):
        elem.tail = pad


def ion_species(structure_xml, ion_tag="ion0"):
    """Element names of the ions, in file order, read from <particleset name="ion0">."""
    root = ET.parse(str(structure_xml)).getroot()
    for pset in root.iter("particleset"):
        if pset.get("name") == ion_tag:
            names = [g.get("name") for g in pset.findall("group")]
            if names:
                return names
    raise ValueError("no <particleset name=%r> with <group> children in %s" % (ion_tag, structure_xml))


def _zeros(n):
    return " ".join("0.0" for _ in range(n))


def make_j1(species, size, rcut):
    j1 = ET.Element("jastrow", name="J1", type="One-Body", function="Bspline", source="ion0", print="yes")
    for el in species:
        corr = ET.SubElement(j1, "correlation", rcut=str(rcut), size=str(size), cusp="0", elementType=el)
        coef = ET.SubElement(corr, "coefficients", id="e" + el, type="Array")
        coef.text = _zeros(size)
    return j1


def make_j2(size, rcut):
    j2 = ET.Element("jastrow", name="J2", type="Two-Body", function="Bspline", print="yes")
    for ident, b in (("uu", "u"), ("ud", "d")):
        corr = ET.SubElement(j2, "correlation", rcut=str(rcut), size=str(size), speciesA="u", speciesB=b)
        coef = ET.SubElement(corr, "coefficients", id=ident, type="Array")
        coef.text = _zeros(size)
    return j2


def make_j3(species, isize, esize, rcut):
    j3 = ET.Element("jastrow", name="J3", type="eeI", function="polynomial", source="ion0", print="yes")
    for el in species:
        uu = ET.SubElement(j3, "correlation", ispecies=el, especies="u", isize=str(isize), esize=str(esize),
                           rcut=str(rcut))
        ET.SubElement(uu, "coefficients", id="uu" + el, type="Array", optimize="yes").text = "\n"
        ud = ET.SubElement(j3, "correlation", ispecies=el, especies1="u", especies2="d", isize=str(isize),
                           esize=str(esize), rcut=str(rcut))
        ET.SubElement(ud, "coefficients", id="ud" + el, type="Array", optimize="yes").text = "\n"
    return j3


def build_wavefunction(wfj_xml, structure_xml, out_xml, j1=(8, 6.0), j2=(8, 8.0), j3=(3, 3, 4.0), with_j3=True):
    """Write `out_xml`: determinant from `wfj_xml`, fresh J1/J2 (size, rcut) and optionally J3 (isize, esize, rcut)."""
    tree = ET.parse(str(wfj_xml))
    wf = next(tree.getroot().iter("wavefunction"), None)
    if wf is None:
        raise ValueError("no <wavefunction> element in %s" % wfj_xml)
    for old in [e for e in wf.findall("jastrow") if e.get("type") in JASTROW_TYPES]:
        wf.remove(old)
    species = ion_species(structure_xml)
    wf.append(make_j1(species, *j1))
    wf.append(make_j2(*j2))
    if with_j3:
        wf.append(make_j3(species, j3[0], j3[1], j3[2]))
    _indent(tree.getroot())
    tree.write(str(out_xml), encoding="utf-8", xml_declaration=True)
    return out_xml


def jastrow_ids(wf_xml):
    """Parameter ids per Jastrow, e.g. {'J1': ['eH', 'eO'], 'J2': ['uu', 'ud'], 'J3': [...]}."""
    ids = {}
    for jas in ET.parse(str(wf_xml)).getroot().iter("jastrow"):
        ids[jas.get("name")] = [c.get("id") for c in jas.iter("coefficients")]
    return ids


def j12_subset(wf_xml):
    """Space separated ids of the one- and two-body parameters (for variational_subset)."""
    ids = jastrow_ids(wf_xml)
    return " ".join(ids.get("J1", []) + ids.get("J2", []))
