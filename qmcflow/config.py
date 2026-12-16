"""Configuration: config.ini (the study) + clusters/<name>.ini (where it runs)."""
import configparser
from pathlib import Path


def _read_ini(path):
    parser = configparser.ConfigParser(inline_comment_prefixes=(";", "#"), interpolation=None)
    if not parser.read(str(path)):
        raise FileNotFoundError("cannot read %s" % path)
    return parser


class Config:
    """Read-only access to the study settings and one cluster profile."""

    def __init__(self, root, cluster, study_file="config.ini"):
        self.root = Path(root).resolve()
        self.study_file = study_file
        self.study = _read_ini(self.root / study_file)
        # "config.smoke.ini" -> tag "smoke"; used to keep results files apart
        self.tag = Path(study_file).stem[len("config"):].strip(".")
        self.cluster_name = cluster
        # analysis-only commands (collect, fit, pickwf) need no cluster profile
        self.cluster = _read_ini(self.root / "clusters" / (cluster + ".ini")) if cluster else None

    # -- generic accessors ---------------------------------------------------------------
    def s(self, section, key, cast=str, fallback=None):
        """Value from config.ini; `cast` may be str, int, float or 'list' (whitespace split).
        `fallback` (a string, cast like a file value) is used when the option is absent."""
        if self.study.has_option(section, key):
            raw = self.study.get(section, key).strip()
        elif fallback is not None:
            raw = str(fallback).strip()
        else:
            raise KeyError("config.ini: missing [%s] %s" % (section, key))
        return raw.split() if cast == "list" else cast(raw)

    def _cluster_raw(self, key):
        """Cluster setting; a [cluster_override] section in the study file wins over clusters/<name>.ini."""
        if self.study.has_option("cluster_override", key):
            return self.study.get("cluster_override", key).strip()
        return self.cluster.get("slurm", key, fallback="").strip()

    def c(self, key, cast=str):
        """Value from the cluster profile ([slurm] section)."""
        raw = self._cluster_raw(key)
        return cast(raw) if raw != "" or cast is str else None

    def c_lines(self, key):
        """Cluster option holding several lines separated by '|'."""
        return [part.strip() for part in self._cluster_raw(key).split("|") if part.strip()]

    @property
    def results_csv(self):
        return "results_%s.csv" % self.tag if self.tag else "results.csv"

    # -- paths -----------------------------------------------------------------------------
    def path(self, key):
        """Path from [paths]; relative paths are taken relative to the project root."""
        value = Path(self.s("paths", key))
        return value if value.is_absolute() else (self.root / value).resolve()

    @property
    def run_dir(self):
        return self.path("run_dir")

    @property
    def common_dir(self):
        return self.path("common_dir")

    # -- derived quantities used in several places --------------------------------------------
    def pseudo_block(self, indent=6, elements=None):
        """The <pseudo .../> lines for the elements in [pseudopotentials] that occur in `elements` (default: all)."""
        nrule = self.study.get("pseudopotentials", "nrule", fallback="").strip()
        configured = [e for e, _ in self.study.items("pseudopotentials") if e != "nrule"]
        if elements is not None:
            wanted = set(x.lower() for x in elements)
            missing = sorted(wanted - set(configured))
            if missing:
                raise KeyError("no pseudopotential configured for element(s): %s" % ", ".join(missing))
        lines = []
        for element, filename in self.study.items("pseudopotentials"):
            if element == "nrule":
                continue
            if elements is not None and element not in wanted:
                continue
            attr = ' nrule="%s"' % nrule if nrule else ""
            lines.append('%s<pseudo elementType="%s" href="%s"%s/>'
                         % (" " * indent, element.capitalize(), filename.strip(), attr))
        return "\n".join(lines)

    def total_cores(self, nodes):
        return nodes * self.c("cores_per_node", int)
