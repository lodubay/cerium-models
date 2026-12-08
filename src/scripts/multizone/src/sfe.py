"""
Code for defining the star formation efficiency (SFE).
"""

from vice.toolkit import J21_sf_law
from .models.utils import logistic

CRITICAL_SURFACE_DENSITY = 1e6 # Msun/kpc^2


class sfe(J21_sf_law):
    r"""
    The fiducial star formation law.
    
    Parameters
    ----------
    area : real number
        The surface area in kpc^2 of the corresponding annulus in a 
        ``milkyway`` disk model.
    mode : str [default: 'sfr']
        The star formation mode in which to run VICE, one of 'sfr', 'ifr', 
        or 'gas'.
    index : real number [default : 1.5]
        The index of the power-law at gas surface densities below 
        ``Sigma_g_break``.
    Sigma_g_break : real number [default : 1.0e+08]
        The critical surface density at which there is a break in the
        Kennicutt-Schmidt relation. The star formation law is linear above this
        value. Assumes units of M$_\odot$ kpc$^{-2}$.
    prefactor : real number [default : 1]
        Pre-factor to scale the star formation efficiency.
    halo_phase : bool [default: False]
        If True, adds a disk collapse or "simmer-to-boil" phase transition
        after the first 2 Gyr.
    twoinfall : bool [default: False]
        If True, doubles the SFE during the first infall phase.
    twoinfall_kwargs : dict [default: {}]
        Dictionary of keyword arguments passed to sfe_step.
    **kwargs : varying types
        Keyword arguments passed to ``J21_sf_law``.
        
    Attributes and functionality are inherited from ``vice.toolkit.J21_sf_law``.
            
    Notes
    ----- 
    The default behavior of ``J21_sf_law`` is modified to produce a single
    power-law with a cutoff at high gas surface density.
    
    """
    def __init__(
            self, 
            area, 
            mode='sfr', 
            index=1.5, 
            Sigma_g_break=CRITICAL_SURFACE_DENSITY, 
            prefactor=1,
            halo_phase=False,
            twoinfall=False,
            twoinfall_kwargs={},
            **kwargs
        ):
        # Set index1 to be different below an arbitrarily small Sigma_g1
        # to avoid divide-by-zero errors
        super().__init__(
            area, 
            mode=mode, 
            index1=1., 
            Sigma_g1=1., 
            index2=index, 
            Sigma_g2=Sigma_g_break, 
            **kwargs
        )
        self.prefactor = prefactor
        self.halo_phase = halo_phase
        if halo_phase:
            self.simmer_to_boil = simmer_to_boil()
        self.twoinfall = twoinfall
        if twoinfall:
            self.sfe_step = sfe_step(**twoinfall_kwargs)
    
    def __call__(self, time, arg2):
        result = self.prefactor * super().__call__(time, arg2)
        if self.halo_phase: result *= (1 + self.simmer_to_boil(time))
        if self.twoinfall: result *= self.sfe_step(time)
        return result
        

class simmer_to_boil(logistic):
    _SFE_PREFACTOR_ = 20
    _SFE_MIDPOINT_TIME_ = 2
    _SFE_DECAY_TIMESCALE_ = 0.25

    def __init__(
            self,
            midpoint = _SFE_MIDPOINT_TIME_,
            scale = _SFE_DECAY_TIMESCALE_,
            minimum = _SFE_PREFACTOR_,
            maximum = 0
        ):
        super().__init__(midpoint = midpoint, scale = scale,
            minimum = minimum, maximum = maximum)
        

class sfe_step:
    _ONSET_ = 4.2
    _FIRST_SFE_ = 2
    _SECOND_SFE_ = 1

    def __init__(self, onset=_ONSET_, sfe1=_FIRST_SFE_, sfe2=_SECOND_SFE_):
        self.onset = onset
        self.sfe1 = sfe1
        self.sfe2 = sfe2

    def __call__(self, time):
        if time < self.onset:
            return 1. / self.sfe1
        else:
            return 1. / self.sfe2
