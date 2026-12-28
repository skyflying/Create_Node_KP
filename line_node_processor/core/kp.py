"""KP (chainage) text: formatting and reading. No QGIS dependency."""
import re


def format_kp(metres, decimals=1, prefix="KP "):
    """1234.56 -> 'KP 1+234.6'. Rounds first, so 999.96 becomes 1+000.0."""
    if metres is None:
        return ""
    value = round(float(metres), decimals)
    sign = "-" if value < 0 else ""
    km, rest = divmod(abs(value), 1000.0)
    text = f"{rest:.{decimals}f}"
    if float(text) >= 1000.0:  # float noise from divmod
        km, text = km + 1, f"{0:.{decimals}f}"
    width = 3 if decimals == 0 else 4 + decimals
    return f"{prefix}{sign}{int(km)}+{text.zfill(width)}"


_NUM = r"\d+(?:\.\d+)?"
_KP = rf"(?:KP|K)?\s*([-−]?)\s*(?:(\d+)\s*\+\s*({_NUM})|({_NUM}))\s*(km|m)?"
_ONE = re.compile(rf"^\s*{_KP}\s*$", re.I)
_RANGE = re.compile(rf"^\s*{_KP}\s*(?:-|–|—|~|～|to|至|到)\s*{_KP}\s*$", re.I)


def _value(groups, unit):
    sign, km, rest, plain, suffix = groups
    if km is not None:
        if float(rest) >= 1000:
            return None  # such as 1+1200: a typing error, not a KP
        v = int(km) * 1000.0 + float(rest)
    else:
        v = float(plain) * ({"km": 1000.0, "m": 1.0}[suffix.lower()] if suffix else unit)
    return 0.0 - v if sign else v


def parse_kp(value, unit=1.0):
    """'KP 12+345.6', '12+345', '1.5 km' or a number -> metres; None if it is not a KP.

    unit: metres per unit for plain numbers without '+' or a suffix (1000 for km).
    """
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value) * unit if value == value else None
    m = _ONE.match(str(value).replace("＋", "+"))
    return _value(m.groups(), unit) if m else None


def _items(text):
    return [t.strip() for t in re.split(r"[\n;,，；、]+", text or "") if t.strip()]


def parse_kp_list(text, unit=1.0):
    """([metres, ...], [text that could not be read, ...])"""
    good, bad = [], []
    for t in _items(text):
        v = parse_kp(t, unit)
        (bad if v is None else good).append(t if v is None else v)
    return good, bad


def parse_ranges(text, unit=1.0):
    """'0+500 - 1+200; 2+000 ~ 2+300' -> ([(from, to), ...], [unreadable, ...])"""
    good, bad = [], []
    for t in _items(text):
        m = _RANGE.match(t.replace("＋", "+"))
        if m:
            a, b = m.groups()[:5], m.groups()[5:]
            if b[4] and not a[4] and a[1] is None:
                a = a[:4] + (b[4],)  # "1.2 - 1.5 km": the unit belongs to both
            a, b = _value(a, unit), _value(b, unit)
        if m and a is not None and b is not None:
            good.append((a, b))
        else:
            bad.append(t)
    return good, bad
