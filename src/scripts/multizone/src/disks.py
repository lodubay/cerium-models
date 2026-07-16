r"""
The diskmodel objects employed in the Johnson et al. (2021) study.
"""

try:
    ModuleNotFoundError
except NameError:
    ModuleNotFoundError = ImportError
try:
    import vice
except (ModuleNotFoundError, ImportError):
    raise ModuleNotFoundError("Could not import VICE.")
if vice.version[:2] < (1, 2):
    raise RuntimeError("""VICE version >= 1.2.0 is required to produce \
Johnson et al. (2021) figures. Current: %s""" % (vice.__version__))
else: pass
import importlib
from .._globals import END_TIME, MAX_SF_RADIUS, ETA_SCALE_RADIUS, SOLAR_CE_S_FRAC
from .migration import diskmigration, gaussian_migration, no_migration
from . import models, dtds, outflows
from .yields.utils import adjusted_agb, decompose_agb_grid
from .models.utils import get_bin_number, interpolate, modified_exponential
from .models.diskmodel import two_component_disk, BHG16
from .sfe import sfe
from .models import mergers
from . import gasflows
import math as m

_SECONDS_PER_GYR_ = 3.1536e16
_KPC_PER_KM_ = 3.24e-17

# Radial gas flow parameters
RADIAL_GAS_FLOW_BETA_PHI_IN = gasflows.logistic_betaphiin(
    midpoint = 12.5, scale = 2.5,
    minimum = 0.8, maximum = 1
)
RADIAL_GAS_FLOW_BETA_PHI_OUT = 0


class diskmodel(vice.milkyway):

    r"""
    A milkyway object tuned to the Johnson et al. (2021) models specifically.

    Parameters
    ----------
    zone_width : ``float`` [default : 0.1]
        The width of each annulus in kpc.
    name : ``str`` [default : "diskmodel"]
        The name of the model; the output will be stored in a directory under
        this name with a ".vice" extension.
    spec : ``str`` [default : "static"]
        A keyword denoting the time-dependence of the star formation history.
        Allowed values:

        - "static"
        - "insideout"
        - "lateburst"
        - "outerburst"
        - "twoinfall"
        - "earlyburst"
        - "staticinfall"
        - "oneinfall"
    
    evol_kwargs : ``dict'' [default: {}]
        Keyword arguments to pass to the star formation history initialization.
    verbose : ``bool`` [default : True]
        Whether or not the run the models with verbose output.
    migration_mode : ``str`` [default : "diffusion"]
        A keyword denoting the time-dependence of stellar migration.
        Allowed values:

        - "diffusion"
        - "linear"
        - "sudden"
        - "post-process"
        - "gaussian"
        - "none"

    migration_time_dep : ``float`` [default: 0.33]
        Power on the time-dependence of radial migration speed (affects
        Gaussian migration only).
    migration_radius_dep : ``float`` [default: 0.61]
        Power on the radial dependence of radial migration speed (affects
        Gaussian migration only).
    migration_strength : ``float`` [default: 2.68]
        Coefficient for the strength of radial migration $\sigma_{\rm RM8}$ in
        kpc (affects Gaussian migration only).
    yields : ``str`` [default: "fiducial"]
        Nucleosynthetic yield set to adopt (must be defined in src.yields).
    delay : ``float`` [default : 0.04]
        Minimum SN Ia delay time in Gyr.
    RIa : ``str`` [default : "powerlaw"]
        A keyword denoting the time-dependence of the SN Ia rate.
        Allowed values:

        - "powerlaw"
        - "plateau"
        - "exponential"
        - "prompt"
        - "triple"

    RIa_kwargs : ``dict`` [default: {}]
        Keyword arguments to pass to the delay-time distribution initialization
    seed : ``int`` [default: 42]
        Random number generator seed.
    radial_gas_velocity : ``float`` [default: 0]
        Radial gas flow velocity in km/s. Positive denotes an outward gas flow.
    has_outflows : ``bool`` [default: True]
        If False, sets the outflow mass-loading factor to 0 at all radii.
    pre_enrichment : ``float`` [default: -inf]
        The [X/H] abundance of the infalling gas at late times. The infall
        metallicity starts at 0 and increases exponentially to the specified
        value on a 2 Gyr timescale. If -inf, infalling gas is pristine 
        throughout the simulation.
    pre_alpha_enhancement : ``float`` [default: 0]
        The [alpha/M] enhancement of infalling gas at late times. Increases
        the pre-enrichment abundance of O, Mg, and Si.
    local_disk_ratio : ``float`` [default: 0.12]
        The thick-to-thin disk surface density ratio in the Solar annulus.
    sfe_factor : ``float`` [default: 1]
        Factor to scale the star formation efficiency timescale.
    kwargs : varying types
        Other keyword arguments to pass ``vice.milkyway``.

    Attributes and functionality are inherited from ``vice.milkyway``.
    """

    def __init__(
            self, 
            zone_width = 0.1, 
            name = "diskmodel", 
            spec = "insideout",
            evol_kwargs = {},
            verbose = True, 
            migration_mode = "gaussian", 
            yields = "yZ1",
            agb_yields = "cristallo11",
            agb_amp = 1,
            agb_mscale = 1,
            agb_Zscale = 1,
            agb_mscale_frac = 1,
            r_channel = "ccsne",
            delay = 0.04, 
            RIa = "plateau", 
            RIa_kwargs={}, 
            seed=42, 
            radial_gas_flows = "none",
            radial_gas_velocity = 0., 
            merger_reference_model = "reference",
            merger_surface_density_mode = "exponential",
            merger_mass_ratio = 1/3,
            has_outflows=True, 
            eta_solar=None,
            migration_time_dep=0.33, 
            migration_radius_dep=0.61,
            migration_strength=2.68, 
            pre_enrichment=float("-inf"), 
            pre_alpha_enhancement=0., 
            local_disk_ratio=0.12, 
            sfe_factor=1,
            halo_simmer_to_boil=False,
            **kwargs
        ):
        # Set the yields for Mg, Fe
        importlib.import_module(f'.yields.{yields}', 'multizone.src')
        # Set the AGB yield of Ce
        if agb_mscale_frac == 1:
            vice.yields.agb.settings["ce"] = adjusted_agb(
                "ce", 
                study=agb_yields,
                amp=agb_amp,
                mscale=agb_mscale,
                Zscale=agb_Zscale,
            )
        # Option to modify some fraction of AGB yields independently
        # (e.g., to accommodate blue stragglers)
        elif agb_mscale_frac < 1 and agb_mscale_frac > 0:
            vice.yields.agb.settings["ce"] = decompose_agb_grid(
                "ce",
                study = agb_yields,
                amplitudes = [agb_amp * (1 - agb_mscale_frac), agb_amp * agb_mscale_frac],
                mscales = [1, agb_mscale],
                Zscales = [agb_Zscale, agb_Zscale],
            )
        else:
            raise ValueError("Mass-scaled AGB fraction must be between 0 and 1.")
        # Set the r-process yield of Ce
        rproc_yield = (1 - SOLAR_CE_S_FRAC) * (
            vice.yields.ccsne.settings["mg"] * vice.solar_z["ce"] / vice.solar_z["mg"]
        )
        if r_channel == "ccsne":
            vice.yields.ccsne.settings["ce"] = rproc_yield
            vice.yields.sneia.settings["ce"] = 0.
        elif r_channel == "sneia":
            vice.yields.ccsne.settings["ce"] = 0.
            vice.yields.sneia.settings["ce"] = rproc_yield
        elif r_channel == "none":
            vice.yields.ccsne.settings["ce"] = 0.
            vice.yields.sneia.settings["ce"] = 0.
        else:
            raise ValueError("Unsupported value for 'r_channel'.")
        super().__init__(zone_width = zone_width, name = name,
            verbose = verbose, **kwargs)
        # Migration prescription
        if self.zone_width <= 0.2 and self.dt <= 0.02 and self.n_stars >= 6:
            Nstars = 3102519
        else:
            Nstars = 2 * int(MAX_SF_RADIUS / zone_width * END_TIME / self.dt *
                self.n_stars)
        analogdata_filename = "%s_analogdata.out" % name
        if migration_mode == "gaussian":
            self.migration.stars = gaussian_migration(self.annuli, seed = seed,
                    zone_width = zone_width, filename = analogdata_filename,
                    post_process = self.simple, time_power = migration_time_dep,
                    radius_power = migration_radius_dep, sigma_rm8 = migration_strength)
        elif migration_mode == "none":
            self.migration.stars = no_migration(self.annuli, 
                                                filename=analogdata_filename)
        else:
            self.migration.stars = diskmigration(self.annuli,
                    N = Nstars, mode = migration_mode, 
                    filename = analogdata_filename)
        # Outflow mass-loading factor
        if has_outflows:
            if eta_solar is not None:
                self.mass_loading = outflows.exponential(
                    solar_value=eta_solar, scale_radius=ETA_SCALE_RADIUS
                )
            elif yields == "J21" or yields == "JW20":
                self.mass_loading = vice.milkyway.default_mass_loading
            elif yields == "yZ1":
                self.mass_loading = outflows.yZ1
            elif yields == "yZ2":
                self.mass_loading = outflows.yZ2
            else:
                self.mass_loading = outflows.equilibrium()
        else:
            self.mass_loading = outflows.no_outflows
        # Prescription for disk surface density as a function of radius
        disk_density_model = two_component_disk.from_local_ratio(
            local_ratio = local_disk_ratio
        )
        # Set the SF mode - infall vs star formation rate
        if spec.lower() in [
            "twoinfall", 
            "earlyburst", 
            "staticinfall",
            "oneinfall",
            "retromerger"
        ]:
            self.mode = "ifr"
            for zone in self.zones: zone.Mg0 = 0.
            # disk density model for proper infall rate normalization
            evol_kwargs["diskmodel"] = disk_density_model
            # specify mass-loading factor for infall mode normalization
            evol_kwargs["mass_loading"] = self.mass_loading
            if radial_gas_velocity:
                evol_kwargs["vgas"] = radial_gas_velocity * _KPC_PER_KM_ * _SECONDS_PER_GYR_
        else:
            self.mode = "sfr"
        # Merger models
        if spec == "retromerger":
            if merger_mass_ratio > 0:
                ref = vice.output(merger_reference_model)
                mass = 0
                diff = [abs(_ - mergers.GSE_REFERENCE_TIME) for _ in
                    ref.zones["zone0"].history["time"]]
                idx = diff.index(min(diff))
                for i in range(len(ref.zones.keys())):
                    mass += ref.zones["zone%d" % (i)].history["mgas"][idx]
                evol_kwargs["mgas"] = mass * merger_mass_ratio
            else:
                evol_kwargs["mgas"] = 0
        # Star formation history
        self.evolution = star_formation_history(
            spec = spec,
            zone_width = zone_width, 
            gradient = disk_density_model.gradient,
            **evol_kwargs
        )
        # Set the Type Ia delay time distribution and star formation law
        dtd = delay_time_distribution(dist = RIa, tmin = delay, **RIa_kwargs)
        for i in range(self.n_zones):
            # set the delay time distribution and minimum Type Ia delay time
            self.zones[i].delay = delay
            self.zones[i].RIa = dtd
            # set the star formation efficiency timescale within 15.5 kpc
            mean_radius = (self.annuli[i] + self.annuli[i + 1]) / 2
            if mean_radius <= MAX_SF_RADIUS:
                area = m.pi * (self.annuli[i + 1]**2 - self.annuli[i]**2)
                sfe_kwargs = dict(
                    mode=self.mode,
                    prefactor=sfe_factor, 
                    halo_phase=halo_simmer_to_boil,
                )
                if spec.lower() == "twoinfall":
                    sfe_kwargs["twoinfall"] = True
                    sfe_kwargs["twoinfall_kwargs"] = dict(
                        onset=self.evolution._evol[i].onset
                    )
                self.zones[i].tau_star = sfe(area, **sfe_kwargs)

        # Metallicity of infalling gas
        if not m.isinf(pre_enrichment):
            for i in range(self.n_zones):
                self.zones[i].Zin = {}
                for e in self.zones[i].elements:
                    # Optional alpha-enhancement
                    if e.lower() in ["o", "mg", "si"]:
                        self.zones[i].Zin[e] = modified_exponential(
                            norm = vice.solar_z[e] * 10**(
                                pre_enrichment + pre_alpha_enhancement
                            ),
                            rise = 2,
                            timescale = float("inf")
                        )
                    else:
                        self.zones[i].Zin[e] = modified_exponential(
                            norm = vice.solar_z[e] * 10**pre_enrichment,
                            rise = 2,
                            timescale = float("inf")
                        )
            
        
        # setup radial gas flow
        if radial_gas_flows is not "none":
            kwargs = {
                "dr": zone_width,
                "dt": self.dt
            }
            if self.mode == "ifr":
                self.migration.gas.callback = True
                kwargs["outfilename"] = None
            else:
                kwargs["outfilename"] = "%s_gasvelocities.out" % (self.name)
            callkwargs = {}
            if radial_gas_flows == "constant":
                if self.mode == "ifr":
                    for i in range(self.n_zones):
                        for j in range(self.n_zones):
                            if spec == "oneinfall":
                                obj = gasflows.constant_ifrmode
                            # elif spec == "retromerger":
                            #     raise ValueError("Need to set up gas flows.")
                            else:
                                raise ValueError(
                                    "Constant radial gas flows are not yet \
                                    supported with this SFH."
                                )
                            if abs(i - j) == 1:
                                self.migration.gas[i][j] = obj(
                                    i * zone_width,
                                    radial_gas_velocity,
                                    inward = i > j,
                                    **kwargs
                                )
                            else: pass
                else:
                    self.radialflow = gasflows.constant_sfrmode(
                        radial_gas_velocity, **kwargs
                    )
            # elif radial_gas_flows == "oscillatory":
            #     self.radialflow = gasflows.oscillatory(
            #         inputs.RADIAL_GAS_FLOW_MEAN,
            #         inputs.RADIAL_GAS_FLOW_AMPLITUDE,
            #         inputs.RADIAL_GAS_FLOW_PERIOD,
            #         **kwargs)
            # elif radial_gas_flows == "linear":
            #     self.radialflow = gasflows.linear(
            #         dvdr = inputs.RADIAL_GAS_FLOW_DVDR,
            #         **kwargs)
            # elif inputs.RADIAL_GAS_FLOWS == "amd_pwd":
            #     if self.mode == "ifr":
            #         mstar_container = gasflows.container()
            #         mstar_container.mstar = 0
            #         mstar_container.sfrs = self.n_zones * [0.]
            #         for i in range(self.n_zones):
            #             for j in range(self.n_zones):
            #                 if spec == "expifr":
            #                     bphiin = inputs.RADIAL_GAS_FLOW_BETA_PHI_IN
            #                 elif spec == "expifr_gse":
            #                     bphiin = mergers.beta_phi_in_GSE(
            #                         zone_width * (i + 0.5),
            #                         dr = zone_width,
            #                         dt = self.dt)
            #                 else: raise ValueError("Bruh")
            #                 bphiout = inputs.RADIAL_GAS_FLOW_BETA_PHI_OUT
            #                 if abs(i - j) == 1:
            #                     self.migration.gas[i][j] = gasflows.amd_pwd_ifrmode(
            #                         i * zone_width,
            #                         self,
            #                         inward = i > j,
            #                         mstar_container = mstar_container,
            #                         gamma = inputs.RADIAL_GAS_FLOW_PWDGAMMA,
            #                         beta_phi_in = bphiin,
            #                         beta_phi_out = bphiout,
            #                         **kwargs)
            #                 else: pass
            #     else: raise ValueError("Bruh")
            elif radial_gas_flows == "angular_momentum_dilution":
                if self.mode == "ifr":
                    for i in range(self.n_zones):
                        for j in range(self.n_zones):
                            if spec == "oneinfall":
                                bphiin = RADIAL_GAS_FLOW_BETA_PHI_IN
                            elif spec == "retromerger":
                                bphiin = mergers.beta_phi_in_GSE(
                                    zone_width * (i + 0.5),
                                    dr = zone_width,
                                    dt = self.dt
                                )
                            else:
                                raise ValueError(
                                    "Angular momentum dilution not currently \
                                    supported with this SFH."
                                )
                            # bphiout = inputs.RADIAL_GAS_FLOW_BETA_PHI_OUT
                            bphiout = 0
                            if abs(i - j) == 1:
                                self.migration.gas[i][j] = gasflows.amd_ifrmode(
                                    i * zone_width,
                                    self,
                                    inward = i > j,
                                    beta_phi_in = bphiin,
                                    beta_phi_out = bphiout,
                                    **kwargs
                                )
                            else: pass
                else:
                    self.radialflow = gasflows.amd_sfrmode(self,
                        beta_phi_in = RADIAL_GAS_FLOW_BETA_PHI_IN,
                        beta_phi_out = RADIAL_GAS_FLOW_BETA_PHI_OUT,
                        **kwargs
                    )
            # elif inputs.RADIAL_GAS_FLOWS == "potential_well_deepening":
            #     self.radialflow = gasflows.pwd(self,
            #         gamma = inputs.RADIAL_GAS_FLOW_PWDGAMMA, **kwargs)
            # elif inputs.RADIAL_GAS_FLOWS == "ora":
            #     self.radialflow = gasflows.ora(self, **kwargs)
            #     callkwargs["recycling"] = 0.4
            else:
                raise ValueError(
                    f"Unrecognized radial gas flow setting: {radial_gas_flows}"
                )

            if self.mode == "ifr":
                self.outfile = open("%s_gasvelocities.out" % (self.name), 'w')
                self.outfile.write("# Time [Gyr]    ")
                self.outfile.write("Radius [kpc]    ")
                self.outfile.write("ISM radial velocity [kpc/Gyr]\n")
                for i in range(self.n_zones):
                    for j in range(self.n_zones):
                        if isinstance(self.migration.gas[i][j], gasflows.base):
                            self.migration.gas[i][j].outfile = self.outfile
                        else: pass
            else:
                self.radialflow.setup(self, **callkwargs)

    def run(self, *args, **kwargs):
        out = super().run(*args, **kwargs)
        self.migration.stars.close_file()
        return out

    @classmethod
    def from_config(cls, config, **kwargs):
        r"""
        Obtain a ``diskmodel`` object with the parameters encoded into a
        ``config`` object.

        **Signature**: diskmodel.from_config(config, **kwargs)

        Parameters
        ----------
        config : ``config``
            The ``config`` object with the parameters encoded as attributes.
            See src/simulations/config.py.
        **kwargs : varying types
            Additional keyword arguments to pass to ``diskmodel.__init__``.

        Returns
        -------
        model : ``diskmodel``
            The ``diskmodel`` object with the proper settings.
        """
        model = cls(zone_width = config.zone_width, **kwargs)
        model.dt = config.timestep_size
        model.n_stars = config.star_particle_density
        model.bins = config.bins
        model.elements = config.elements
        return model


class star_formation_history:

    r"""
    The star formation history (SFH) of the model galaxy. This object will be
    used as the ``evolution`` attribute of the ``diskmodel``.

    Parameters
    ----------
    spec : str, optional [default: 'static']
        Name of the evolution scheme.
    gradient : <function> [default: BHG16().gradient]
        The radial density gradient as a function of radius in kpc.
    zone_width : float, optional [default: 0.1]
        Width of annular zones in kpc.
    dt = float, optional [default: 0.01]
        Simulation timestep in Gyr.
    **kwargs passed to the SFH class.

    Calling
    -------
    - Parameters

        radius : ``float``
            Galactocentric radius in kpc.
        time : ``float``
            Simulation time in Gyr.
    """
    def __init__(
            self, 
            spec = "static", 
            gradient=BHG16().gradient,
            zone_width = 0.1, 
            dt = 0.01,
            **kwargs
        ):
        self.gradient = gradient
        self._radii = []
        self._evol = []
        i = 0
        max_radius = 20 # kpc, defined by ``vice.milkyway`` object.
        while (i + 1) * zone_width < max_radius:
            self._radii.append((i + 0.5) * zone_width)
            self._evol.append(
                {
                    "static":             models.static,
                    "insideout":          models.insideout,
                    "lateburst":          models.lateburst,
                    "outerburst":         models.outerburst,
                    "staticinfall":       models.staticinfall,
                    "oneinfall":          models.oneinfall,
                    "twoinfall":          models.twoinfall,
                    "retromerger":        models.oneinfall_with_GSE,
                }[spec.lower()](
                    (i + 0.5) * zone_width, 
                    dr = zone_width,
                    dt = dt,
                    **kwargs
                ))
            i += 1

    def __call__(self, radius, time):
        # The milkyway object will always call this with a radius in the
        # self._radii array, but this ensures a continuous function of radius
        if radius > MAX_SF_RADIUS:
            return 0
        else:
            idx = get_bin_number(self._radii, radius)
            if idx != -1:
                val = self.gradient(radius) * interpolate(self._radii[idx],
                    self._evol[idx](time), self._radii[idx + 1],
                    self._evol[idx + 1](time), radius)
            else:
                val = self.gradient(radius) * interpolate(self._radii[-2],
                    self._evol[-2](time), self._radii[-1], self._evol[-1](time),
                    radius)
            return max(val, 0) # Ensure no negative values


class delay_time_distribution:
    """
    The delay time distribution (DTD) of Type Ia supernovae (SNe Ia) in the
    model galaxy. This object will be used as the ``RIa`` attribute of each zone
    in the ``diskmodel``.

    Parameters
    ----------'
    dist : str [default: "powerlaw"]
        A keyword denoting the delay-time distribution of SNe Ia.
    tmin : float [default: 0.04]
        The minimum SN Ia delay time in Gyr.
    tmax : float [default: 13.2]
        The maximum SN Ia delay time in Gyr.
    kwargs : dict
        Keyword arguments passed to the DTD initialization.

    Calling
    -------
    - Parameters

        time : ``float``
            Simulation time in Gyr.
    """

    def __init__(self, dist="powerlaw", tmin=0.04, tmax=END_TIME, **kwargs):
        self.tmin = tmin
        self.tmax = tmax
        self._dtd = {
            "powerlaw":         dtds.powerlaw,
            "plateau":          dtds.plateau,
            "exponential":      dtds.exponential,
            "prompt":           dtds.prompt,
            "greggio05_single": dtds.greggio05_single,
            "greggio05_double": dtds.greggio05_double,
            "triple":           dtds.triple,
        }[dist.lower()](tmin=tmin, tmax=tmax, **kwargs)

    def __call__(self, time):
        if time >= self.tmin and time <= self.tmax:
            return self._dtd(time)
        else:
            return 0.
