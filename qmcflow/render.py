"""Tiny template engine: @@NAME@@ placeholders.

Unlike string.Template this does not collide with `$` in shell scripts or `%` in anything, and it
raises an error if a placeholder is left unfilled (unless it is listed in `keep`)."""
import re

_PLACEHOLDER = re.compile(r"@@([A-Za-z0-9_]+)@@")


def render(text, values, keep=()):
    """Fill @@NAME@@ from `values`.  Names in `keep` are left untouched for a later pass."""
    needed = set(_PLACEHOLDER.findall(text)) - set(keep)
    missing = sorted(needed - set(values))
    if missing:
        raise KeyError("template placeholders without a value: " + ", ".join(missing))

    def sub(match):
        name = match.group(1)
        return match.group(0) if name in keep else str(values[name])

    return _PLACEHOLDER.sub(sub, text)


def render_file(template_path, values, keep=()):
    with open(str(template_path)) as handle:
        return render(handle.read(), values, keep)
