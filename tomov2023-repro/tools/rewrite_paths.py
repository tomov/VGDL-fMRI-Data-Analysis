"""Rewrite hardcoded absolute cache paths in the original analysis code to
fullfile(get_mat_dir(), '<file>').  Logs every change to stdout."""
import re, sys, pathlib
root = pathlib.Path(sys.argv[1])
pat = re.compile(r"'(?:/n/holystore01|/n/holyscratch01|/Volumes/fMRI-2)/[^']*?/(?:mat|mat_from_lab|Mac_mat|VGDL_rc_mat)/([^']*)'")
gp  = re.compile(r"^\s*addpath\(genpath\('/ncf/gershman/Lab/scripts/gpml'\)\);?.*$", re.M)
for f in sorted(root.glob('*.m')):
    s = f.read_text(errors='surrogateescape'); orig = s
    s = pat.sub(lambda m: "fullfile(get_mat_dir(), '%s')" % m.group(1), s)
    s = gp.sub("% (gpml is added to the path by repro_setup.m)", s)
    if s != orig:
        n = len(pat.findall(orig)) + len(gp.findall(orig))
        f.write_text(s, errors='surrogateescape'); print(f"{f.name}: {n} replacements")
