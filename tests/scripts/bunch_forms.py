#!/usr/bin/env python3
"""
Write bunch files of forms that are not Gaussian, each as a map of a Gaussian bunch file.

  bunch_forms.py --form flat|horn|halo|modulated --sig-z <m> --l-coop <m> --sig-pz <rms>
                 [--seed N] <gaussian.h5> <out.h5>

The Gaussian file is one that Bmad generated from the description of a bunch with the rms
length sig_z and the relative energy spread sig_pz, with no correlation among its
coordinates. Each form keeps the charge, the peak current and the rms emittances of that
bunch. A map moves every particle of the file, so that a file of M particles gives a file
of M particles of the form, and a file of single electrons gives single electrons.
gaussian_electrons generates a Gaussian bunch of single electrons for the maps.

flat       A uniform current between two sharp edges. The arrival position s of a particle
           becomes L (Phi(s / sig_z) - 1/2), where Phi is the normal distribution function
           and L = sqrt(2 pi) sig_z is the length whose uniform current is the peak current
           of the Gaussian.
horn       A Gaussian horn of current on a uniform pedestal. The full width of the horn at
           half its height is the cooperation length l_coop, and the current of the
           pedestal is 1 / PEDESTAL of the peak current, which is that of the Gaussian. The
           horn stands at the center of the pedestal. The arrival position becomes the
           inverse of the distribution function of that current at Phi(s / sig_z).
halo       The Gaussian current with HALO_SHARE of the particles in a transverse halo. The
           four transverse coordinates of those particles are multiplied by HALO_WIDTH and
           those of every particle are then divided by the root of
           1 + HALO_SHARE (HALO_WIDTH**2 - 1), which restores the rms emittances. The
           particles of the halo are chosen with --seed.
modulated  The Gaussian bunch with a sinusoidal modulation of its energy. The relative
           momentum deviation of a particle is raised by MOD_AMPLITUDE sig_pz
           sin(2 pi s / (MOD_PERIOD l_coop)).

form_moments gives, for each form, the moments that the distribution has, and
tests/scripts/check_electron_load.py holds the files to them. The script
tests/scripts/measure_electrons_forms.py writes the files of the record el-forms of
docs/electrons-mode.md with these maps.
"""

from __future__ import annotations

import argparse
import math
import pathlib

import numpy as np
from scipy.special import ndtr

from bunchfile import C_LIGHT, EV_C, read_bunch, write_bunch

FORMS = ("flat", "horn", "halo", "modulated")
# The peak current over the current of the pedestal of the horn.
PEDESTAL = 5.0
# The share of the particles in the halo and the factor on their transverse coordinates.
HALO_SHARE = 0.1
HALO_WIDTH = 3.0
# The amplitude of the modulation in units of sig_pz and its period in units of l_coop.
MOD_AMPLITUDE = 3.0
MOD_PERIOD = 2.0
FWHM = 2 * math.sqrt(2 * math.log(2))
E_CHARGE = 1.602176634e-19


def horn_shape(sig_z, l_coop):
    """The rms length of the horn, its share of the charge and the length of the pedestal.
    The current at the center is that of the pedestal and of the horn together, the peak
    current I of the Gaussian, so that the horn has the peak I (1 - 1 / PEDESTAL) and the
    share (1 - 1 / PEDESTAL) sig_h / sig_z of the charge."""
    sig_h = l_coop / FWHM
    share = (1 - 1 / PEDESTAL) * sig_h / sig_z
    length = PEDESTAL * (1 - share) * math.sqrt(2 * math.pi) * sig_z
    return sig_h, share, length


def horn_cdf(s, sig_z, l_coop):
    """The distribution function of the arrival position of the horn on its pedestal."""
    sig_h, share, length = horn_shape(sig_z, l_coop)
    return (1 - share) * np.clip(s / length + 0.5, 0, 1) + share * ndtr(s / sig_h)


def horn_position(p, sig_z, l_coop, n_table=400001):
    """The arrival position at which the distribution function of the horn is p, by linear
    interpolation in a table of n_table positions over the pedestal. The charge of the horn
    outside the pedestal is below 1e-100 of it for a pedestal of ten cooperation lengths."""
    _, _, length = horn_shape(sig_z, l_coop)
    s = np.linspace(-0.5 * length, 0.5 * length, n_table)
    cdf = horn_cdf(s, sig_z, l_coop)
    cdf[0], cdf[-1] = 0.0, 1.0
    return np.interp(p, cdf, s)


def to_form(b, form, sig_z, l_coop, sig_pz, seed=0):
    """Map the Gaussian bunch b, the dict of bunchfile.read_bunch, to a form. The total
    momentum of a particle is kept by every map but that of the modulation, which changes
    it by the modulation alone."""
    out = {k: np.array(v, dtype=float) if k != "p0c" else v for k, v in b.items()}
    t_mean = np.average(b["t"], weights=b["w"])
    s = C_LIGHT * (b["t"] - t_mean)
    p = np.sqrt(b["px"] ** 2 + b["py"] ** 2 + b["pz"] ** 2)
    if form == "gauss":
        pass
    elif form == "flat":
        out["t"] = t_mean + math.sqrt(2 * math.pi) * sig_z * (ndtr(s / sig_z) - 0.5) / C_LIGHT
    elif form == "horn":
        out["t"] = t_mean + horn_position(ndtr(s / sig_z), sig_z, l_coop) / C_LIGHT
    elif form == "halo":
        rng = np.random.default_rng(seed)
        n = len(s)
        in_halo = rng.permutation(n)[:int(round(HALO_SHARE * n))]
        factor = np.ones(n)
        factor[in_halo] = HALO_WIDTH
        factor /= math.sqrt(1 + HALO_SHARE * (HALO_WIDTH ** 2 - 1))
        for k in ("x", "y", "px", "py"):
            out[k] = b[k] * factor
    elif form == "modulated":
        # The momentum records are in kg m / s and the reference momentum in eV / c.
        p = p + (b["p0c"] * EV_C) * MOD_AMPLITUDE * sig_pz * np.sin(2 * math.pi * s / (MOD_PERIOD * l_coop))
    else:
        raise ValueError(f"no form {form}")
    out["pz"] = np.sqrt(p ** 2 - out["px"] ** 2 - out["py"] ** 2)
    return out


def gaussian_electrons(template, n, seed):
    """A Gaussian bunch of n particles, each one electron, as the dict of
    bunchfile.read_bunch. The particles are independent normal deviates with the mean and
    the covariance of the particles of template, a Gaussian bunch file that Bmad generated.
    Bmad gives the particles of such a file the second moments of the description exactly."""
    b = read_bunch(template)
    rng = np.random.default_rng(seed)
    p = np.sqrt(b["px"] ** 2 + b["py"] ** 2 + b["pz"] ** 2)
    u = np.vstack([b["x"], b["px"], b["y"], b["py"], b["t"], p])
    w = b["w"] / b["w"].sum()
    mean = u @ w
    cov = (u - mean[:, None]) * w @ (u - mean[:, None]).T
    # A unit of each coordinate, so that the factor of the covariance is well conditioned.
    unit = np.sqrt(np.diag(cov))
    chol = np.linalg.cholesky(cov / np.outer(unit, unit))
    out = dict(p0c=b["p0c"], w=np.full(n, E_CHARGE))
    v = np.empty((6, n))
    for lo in range(0, n, 1 << 20):
        g = rng.standard_normal((6, min(1 << 20, n - lo)))
        v[:, lo:lo + g.shape[1]] = mean[:, None] + unit[:, None] * (chol @ g)
    out["x"], out["px"], out["y"], out["py"], out["t"] = v[0], v[1], v[2], v[3], v[4]
    out["pz"] = np.sqrt(v[5] ** 2 - v[1] ** 2 - v[3] ** 2)
    return out


def form_moments(form, sig_z, l_coop, sig_pz):
    """The moments of a form that a file is held to, by name: the rms of the arrival
    position in m, the share of the charge within l_coop / 2 of the center, the kurtosis
    of x, the rms relative momentum deviation, and the amplitude of the modulation, which
    is the mean of the deviation times sin(2 pi s / period) over the mean of the square of
    the sine. The Gaussian has the values of the key gauss."""
    def within(sig):
        return math.erf(0.5 * l_coop / (sig * math.sqrt(2)))

    period = MOD_PERIOD * l_coop
    m = dict(rms_s=sig_z, share_center=within(sig_z), kurtosis_x=3.0, rms_delta=sig_pz, amplitude=0.0)
    if form == "flat":
        length = math.sqrt(2 * math.pi) * sig_z
        m.update(rms_s=length / math.sqrt(12), share_center=l_coop / length)
    elif form == "horn":
        sig_h, share, length = horn_shape(sig_z, l_coop)
        m.update(rms_s=math.sqrt((1 - share) * length ** 2 / 12 + share * sig_h ** 2),
                 share_center=(1 - share) * l_coop / length + share * within(sig_h))
    elif form == "halo":
        total = 1 + HALO_SHARE * (HALO_WIDTH ** 2 - 1)
        m.update(kurtosis_x=3 * (1 + HALO_SHARE * (HALO_WIDTH ** 4 - 1)) / total ** 2)
    elif form == "modulated":
        # The mean of the square of the sine over a Gaussian current.
        sin2 = 0.5 * (1 - math.exp(-2 * (2 * math.pi * sig_z / period) ** 2))
        a = MOD_AMPLITUDE * sig_pz
        m.update(rms_delta=math.sqrt(sig_pz ** 2 + a ** 2 * sin2), amplitude=a)
    return m


def measured_moments(b, l_coop):
    """The moments of form_moments as a bunch file has them, with the weights of its
    particles. The momentum deviation is relative to the reference momentum of the file."""
    w = b["w"] / b["w"].sum()
    s = C_LIGHT * b["t"]
    s = s - np.sum(w * s)
    x = b["x"] - np.sum(w * b["x"])
    delta = np.sqrt(b["px"] ** 2 + b["py"] ** 2 + b["pz"] ** 2) / (b["p0c"] * EV_C) - 1
    delta = delta - np.sum(w * delta)
    sine = np.sin(2 * math.pi * s / (MOD_PERIOD * l_coop))
    return dict(rms_s=math.sqrt(np.sum(w * s ** 2)), share_center=float(np.sum(w[np.abs(s) < 0.5 * l_coop])),
                kurtosis_x=float(np.sum(w * x ** 4) / np.sum(w * x ** 2) ** 2),
                rms_delta=math.sqrt(np.sum(w * delta ** 2)),
                amplitude=float(np.sum(w * delta * sine) / np.sum(w * sine ** 2)))


def write_form(gaussian, path, form, sig_z, l_coop, sig_pz, seed=0):
    """Write the file path of a form from the Gaussian bunch file, which is also the
    template of the file."""
    write_bunch(gaussian, path, to_form(read_bunch(gaussian), form, sig_z, l_coop, sig_pz, seed))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("gaussian")
    p.add_argument("out")
    p.add_argument("--form", choices=FORMS, required=True)
    p.add_argument("--sig-z", type=float, required=True)
    p.add_argument("--l-coop", type=float, required=True)
    p.add_argument("--sig-pz", type=float, required=True)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    write_form(pathlib.Path(a.gaussian), pathlib.Path(a.out), a.form, a.sig_z, a.l_coop, a.sig_pz, a.seed)


if __name__ == "__main__":
    main()
