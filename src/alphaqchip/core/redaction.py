"""Keep credentials out of error messages, tracebacks and run records.

A value is treated as secret when the name it is stored under (an environment
variable or a request header) contains KEY, TOKEN, SECRET, PASSWORD, ... .
Redaction replaces the value, its whitespace-stripped form and its escaped
``repr`` form (Python error messages often quote values with ``%r``) by
``<NAME redacted>``. Values shorter than :data:`MIN_SECRET_LENGTH` characters
are left alone, so flags such as ``1`` or ``true`` do not blank out text.
"""

from __future__ import annotations

import os
import re
from collections.abc import Iterable, Mapping

SECRET_NAME = re.compile(
    r"KEY|TOKEN|SECRET|PASSWORD|PASSWD|CREDENTIAL|AUTHORIZATION|COOKIE", re.IGNORECASE
)
MIN_SECRET_LENGTH = 8


def is_secret_name(name: str) -> bool:
    return SECRET_NAME.search(name) is not None


def secret_items(mapping: Mapping[str, str]) -> list[tuple[str, str]]:
    """``(name, value)`` pairs of ``mapping`` whose names look like credentials."""
    return [(name, value) for name, value in mapping.items() if is_secret_name(name)]


def redact(text: str, secrets: Iterable[tuple[str, str]]) -> str:
    """Replace every form of each secret value in ``text`` by ``<NAME redacted>``."""
    forms: dict[str, str] = {}
    for name, value in secrets:
        for form in (value, value.strip(), repr(value)[1:-1], repr(value.strip())[1:-1]):
            if len(form) >= MIN_SECRET_LENGTH:
                forms.setdefault(form, f"<{name} redacted>")
    for form in sorted(forms, key=len, reverse=True):
        text = text.replace(form, forms[form])
    return text


def redact_environment(text: str, environ: Mapping[str, str] | None = None) -> str:
    """:func:`redact` with the secret-looking variables of the process environment."""
    return redact(text, secret_items(os.environ if environ is None else environ))
