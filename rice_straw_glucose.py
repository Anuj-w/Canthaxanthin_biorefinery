# canthaxanthin simulation and tea
import biosteam as bst
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import flexsolve as flx
from matplotlib.pyplot import plot
from flexsolve import IQ_interpolation
from biosteam.units.design_tools import aeration
from math import ceil, pi
from biosteam import units, Unit, Stream, main_flowsheet
from biosteam.units import Mixer, StorageTank, SolidsSeparator, HXutility
import thermosteam as tmo
from thermosteam import Chemical, Chemicals
from thermosteam.functional import rho_to_V


# pretreatment process and biomass preparation

bst.nbtutorial()

_cal2joule = 4.184
__all__ = ('create_chemicals', 'get_chemical_properties')
def create_chemicals(set_thermo = True):
    chems = Chemicals([])
    def add_chemical(ID, ref = None, **kwargs):
        chemical = Chemical(ID, **kwargs) if ref is None else ref.copy(ID, **kwargs)
        chems.append(chemical)
        return chemical
    def create_chemicals(set_thermo=True):

        chems = Chemicals([])

    def add_chemical(ID, ref=None, **kwargs):
        if ref is None:
            chemical = Chemical(ID, **kwargs)
        else:
            chemical = ref.copy(ID, **kwargs)

        chems.append(chemical)
        return chemical

    # Standard chemicals
    chems = tmo.Chemicals([])

    # Standard chemicals
    for chem in (
        'Ethanol',
        'NaOH',
        'NaCl',
        'H2SO4',
        'AceticAcid',
        'SodiumAcetate',
        'H2O',
        'H2O2',
        'O2',
        'N2',
        'CO2',
    ):
        add_chemical(chem)

    # Glucose is dissolved in the fermentation broth.
    # Lock to liquid phase to prevent an invalid gas-phase
    # thermodynamic calculation.
    glucose = tmo.Chemical('Glucose', phase='l')
    chems.append(glucose)
        
    # Lignocellulosic components

    Lignin = add_chemical(
        'Lignin',
        search_db=False,
        phase='s',
        formula='C8H8O3',
        Hf=-108248 * _cal2joule,
        default=True,
    )

    Cellulose = add_chemical(
        'Cellulose',
        search_db=False,
        phase='s',
        formula='C6H10O5',
        Hf=-233200.06 * _cal2joule,
        default=True,
    )

    Hemicellulose = add_chemical(
        'Hemicellulose',
        search_db=False,
        phase='s',
        formula='C5H8O4',
        Hf=-182100 * _cal2joule,
        default=True,
    )

    # Inert material
    Ash = add_chemical(
        'Ash',
        search_db=True,
        phase='s',
        default=True,
    )

    Solids = add_chemical(
        'Solids',
        search_db=False,
        phase='s',
        MW=1.0,
        rho=1540,
        Cp=1364,
        default=True,
    )
    SilicaGel = add_chemical(
        'SilicaGel',
        search_db=False,
        phase='s',
        formula='SiO2',
        MW=60.084,
        rho=2200,
        default=True,
    )

    # Nutrient / enzyme lumped components

    YeastExtract = add_chemical(
        'YeastExtract',
        search_db=False,
        phase='s',
        formula='CH1.57O0.31N0.29S0.007',
        Hf=-17618 * _cal2joule,
        default=True,
    )

    BT_CGM = add_chemical(
        'BT_CGM',
        search_db=False,
        phase='s',
        # DO NOT assign a molecular formula until its identity/composition
        # is established.
        MW=1.0,
        default=True,
    )
    CornGlutenMeal = add_chemical(
            'CornGlutenMeal',
            search_db=False,
            phase='s',
            # DO NOT assign a molecular formula until its identity/composition
            # is established.
            MW=1.0,
            default=True,
        )

    # Product

    Canthaxanthin = add_chemical(
        'Canthaxanthin',
        search_db=False,
        phase='s',
        formula='C40H52O2',
        default=True,
    )

    # Enzymes: lumped protein representation

    BetaGlucanase = add_chemical(
        'BetaGlucanase',
        search_db=False,
        phase='l',
        formula='CH1.59O0.42N0.24S0.01',
        Hf=-17618 * _cal2joule,
        default=True,
    )

    Cellulase = add_chemical(
        'Cellulase',
        search_db=False,
        phase='s',
        formula='CH1.59O0.42N0.24S0.01',
        Hf=-17618 * _cal2joule,
        default=True,
    )

    # Microbial biomass

    Biomass = add_chemical(
        'Biomass',
        search_db=False,
        phase='s',
        formula='CH1.64O0.39N0.23S0.0035',
        Hf=-23200.01 * _cal2joule,
        default=True,
    )
    solid_density = 1540

    for ID in ('Lignin', 'Cellulose', 'Ash', 'Solids'):
        chem = chems[ID]
        chem.V.add_model(
            rho_to_V(solid_density, chem.MW),
            top_priority=True,
        )

    for chem in chems:
        try:
            chem.default()
        except:
            pass

    chems.compile()
    chems.set_alias('Water', 'H2O')
    if set_thermo:
        tmo.settings.set_thermo(chems)

    return chems

def get_chemical_properties(chemicals, T, P, output = False):
    formulas = [chemical.formula for chemical in chemicals]
    MW = [chemical.MW for chemical in chemicals]
    Hfs = [chemical.Hf for chemical in chemicals]
    HHVs = [chemical.HHV for chemical in chemicals]
    LHVs = [chemical.LHV for chemical in chemicals]
    phases = []
    Tbs = []
    Psats = []
    Vs = []
    Cns = []
    mus = []
    kappas = []

    for chemical in chemicals:
            if chemical.locked_state:
                phases.append(chemical.phase_ref)
                Tbs.append('NA')
                try: Psats.append(chemical.Psat(T=T, P=P))
                except: Psats.append('')
                try: Vs.append(chemical.V(T=T, P=P))
                except: Vs.append('')
                try: Cns.append(chemical.Cn(T=T))
                except: Cns.append('')
                try: mus.append(chemical.mu(T=T, P=P))
                except: mus.append('')
                try: kappas.append(chemical.kappa(T=T, P=P))
                except: kappas.append('')
            else:
                ref_phase = chemical.get_phase(T=T, P=P)
                phases.append(f'variable, ref={ref_phase}')
                Tbs.append(chemical.Tb)
                try: Psats.append(chemical.Psat(T=T, P=P))
                except: Psats.append('')
                try: Vs.append(chemical.V(ref_phase, T=T, P=P))
                except: Vs.append('')
                try: Cns.append(chemical.Cn(ref_phase, T=T))
                except: Cns.append('')
                try: mus.append(chemical.mu(ref_phase, T=T, P=P))
                except: mus.append('')
                try: kappas.append(chemical.kappa(ref_phase, T=T, P=P))
                except: kappas.append('')

    properties = pd.DataFrame(
            {'ID': chemicals.IDs,
            'formula': formulas,
            'MW': MW,
            'HHV': HHVs,
            'LHV': LHVs,
            'Hf': Hfs,
            'phase': phases,
            'boiling point': Tbs,
            'Psat': Psats,
            'V': Vs,
            'Cn': Cns,
            'mu': mus,
            'kappa': kappas}
            )

    if output:
        properties.to_excel('chemical_properties.xlsx', sheet_name='properties')

chems = create_chemicals()
bst.settings.CEPCI = 850
bst.settings.electricity_price = 0.075
steam_utility = bst.settings.get_agent('low_pressure_steam')
bst.settings.heating_agents = [steam_utility]
steam_utility.heat_transfer_efficiency = 0.9
steam_utility.T = 529.2
steam_utility.P = 44e5
steam_utility.regeneration_price = 1.5
bst.main_flowsheet.clear()

price_biomass = {'Rice straw':0.22,
        'Wheat straw':0.22,
        'Sugarcane bagasse':0.22,
        'Sugarcane trash':0.22,
        'Corn cobb':0.22,
        'Waste':0.22,
        }

price_chemical = {
        'Water':0.1,
        'YeastExtract': 0.5,
        'H2SO4':2,
        'Cellulase': 20,
        'BetaGlucanase': 15,
        'H2O2':1,
        'NaOH':1.66,
        'Steam':2,
        'Ethanol':2,
        'O2': 1,
        'N2': 1,
        'CO2': 1,
        'AceticAcid': 1,
        'SodiumAcetate': 1,
        'Glucose': 0.5,
        'CornGlutenMeal': 0.1,
}

chemicals = bst.settings.chemicals
rice_straw = bst.Stream(
    'rice_straw',
    Cellulose = 380,
    Hemicellulose = 250,
    Lignin = 180,
    Ash = 170,
    Solids = 20,
    units = 'kg/hr',
    price = price_biomass['Rice straw']
)
wheat_straw = bst.Stream(
    'wheat_straw',
    Cellulose = 43,
    Hemicellulose = 27,
    Lignin = 22,
    Ash = 7,
    Solids = 1,
    units = 'kg/hr',
    price = price_biomass['Wheat straw']
)
sugarcane_bagasse = bst.Stream(
    'sugarcane_bagasse',
    Cellulose = 43,
    Hemicellulose = 28,
    Lignin = 23,
    Ash = 4,
    Solids = 2,
    units = 'kg/hr',
    price = price_biomass['Sugarcane bagasse']
)
sugarcane_trash = bst.Stream(
    'sugarcane_trash',
    Cellulose = 38,
    Hemicellulose = 29,
    Lignin = 24,
    Ash = 7,
    Solids = 2,
    units = 'kg/hr',
    price = price_biomass['Sugarcane trash']
)
corn_cobb = bst.Stream(
    'corn_cobb',
    Cellulose = 40,
    Hemicellulose = 35,
    Lignin = 18,
    Ash = 2,
    Solids = 5,
    units = 'kg/hr',
    price = price_biomass['Corn cobb']
)
dilution_water = bst.Stream(
    'dilution_water',
    Water = 1000,
    units = 'kg/hr',
    T = 298,
    price = price_chemical['Water']
)
acid = bst.Stream(
    'acid',
    H2SO4 = 15,
    Water = 985,
    units = 'kg/hr',
    price = ((price_chemical['H2SO4'] * 15) + (price_chemical['Water'] * 985))/1000
)
dilution_water_recycle = bst.Stream()
alkali = bst.Stream(
    'alkali',
    NaOH = 15,
    Water = 985,
    units = 'kg/hr',
    price = ((price_chemical['NaOH'] * 15) + (price_chemical['Water'] * 985))/1000
)
bleaching_agent = bst.Stream(
    'bleaching_agent',
    H2O2 = 200,
    Water = 800,
    units = 'kg/hr',
    price = ((price_chemical['H2O2'] * 200) + (price_chemical['Water'] * 800))/1000
)

corn_meal = bst.Stream(
    'corn_meal',
    CornGlutenMeal = 40,
    NaOH = 10,
    Water = 100,
    phase = 'l',
    units = 'kg/hr',
    price = ((price_chemical['CornGlutenMeal']*40 + price_chemical['NaOH']*10 + price_chemical['Water']*100))/150,
)

heated_corn_slurry = units.HXutility(
    'heated_corn_slurry',
    ins = corn_meal,
    T = 353,
)

def calculate_pH(slurry, acid):
    
    # Total liquid water (kmol)
    water = slurry.imol['Water']
    if water <= 1e-9:
        return 7.0  # neutral fallback

    # Strong acid assumption
    H = acid.imol['H2SO4'] * 2  # H2SO4 -> 2H+
    if H <= 1e-12:
        return 7.0

    # pH = -log10([H+])
    return -np.log10(H / water)
class Pretreatment:
    def __init__(self, feed, ):
        self.metal_separator = units.MagneticSeparator(
            'metal_separator',
            ins = feed,
        )
        self.shred_ricestraw = units.Shredder(
            'shred_ricestraw',
            ins = self.metal_separator.outs[0],
        )
        self.pretreated_biomass = self.shred_ricestraw.outs[0]

ricestraw_biomass = Pretreatment(rice_straw, )

class HemicelluloseSection:
    def __init__(self, feed, acid, dilution_water):
        self.crushed_feed = units.CrushingMill(
            'crushed_feed',
            ins = feed,
            split=dict(
                Cellulose=1,
                Hemicellulose=1,
                Lignin=1,
                Ash=1,
                Solids=1,
                Water=1,
                ),
        )
        self.screened_slurry = units.MixTank(
            'screened_slurry',
            ins = [self.crushed_feed.outs[0], dilution_water, dilution_water_recycle],
            outs = dilution_water_recycle,
        )
        self.heated_slurry = units.HXutility(
            'heated_slurry',
            ins = self.screened_slurry.outs[0],
            T = 393.15, heat_transfer_efficiency = 0.9  # or HX_efficiency depending on API
        )
        self.acid_slurry = units.MixTank(
            'acid_slurry',
            ins = [self.heated_slurry.outs[0], acid],
        )
        self.pump_acid_slurry = units.Pump(
            'pump_acid_slurry',
            ins = self.acid_slurry.outs[0],
            P = 3e5,            # Pa (typical low-pressure slurry pump)
        )
        self.separate_solids = units.Clarifier(
            'separate_solids',
            ins = self.pump_acid_slurry.outs[0],
            split = dict(
                Ash = 0.02,
                Hemicellulose = 0.95,
                Cellulose= 0.02,
                Lignin = 0.02,
                Solids = 0.02,
                Water = 0.85,
            )
        )
        
        self.pump_hemicellulose = units.Pump(
            'pump_hemicellulose',
            ins = self.separate_solids.outs[0],
            P = 3e5, 
        )
        self.store_hemicellulose = units.StorageTank(
            'store_hemicellulose',
            ins = self.pump_hemicellulose.outs[0],
            vessel_material = 'Carbon steel',
            tau = 24
        )
        self.liquor = self.store_hemicellulose.outs[0]
        self.solids = self.separate_solids.outs[1]
        
        @self.crushed_feed.add_specification(run=True)
        def ensure_water():
            s = self.crushed_feed.ins[0]
            if s.imass['Water'] < 1e-3:
                s.imass['Water'] = 1e-3
        
hemi = HemicelluloseSection(ricestraw_biomass.pretreated_biomass, acid, dilution_water)

class LigninSection:
    def __init__(self, feed, alkali, acid, dilution_water):
        self.lignocellulose_slurry = units.MixTank(
            'lignocellulose_slurry',
            ins = [feed,alkali],
                   )
        self.pump_lignocellulose_slurry = units.Pump(
            'pump_lignocellulose_slurry',
            ins = self.lignocellulose_slurry.outs[0],
            P = 3e5, 
        )
        self.heated_lignocellulose_slurry = units.HXutility(
            'heated_lignocellulose_slurry',
            ins = self.pump_lignocellulose_slurry.outs[0],
            T = 353.15, heat_transfer_efficiency = 0.9  # or HX_efficiency depending on API
        )
        self.separate_cellulose = units.SolidsCentrifuge(
            'separate_cellulose',
            ins=self.heated_lignocellulose_slurry.outs[0],
            outs=('cellulose_pulp','lignin_liquor'),
            split={
                'Cellulose':0.98,
                'Water':0.98,
                'Lignin':0.01,
                'Ash':0.01,
                'Solids':0.01,
                'Hemicellulose':0.01
            }
        )
        self.pump_lignin_slurry = units.Pump(
            'pump_lignin_slurry',
            ins = self.separate_cellulose.outs[1],
            P = 3e5, 
        )
        self.precipitate_lignin = units.MixTank(
            'precipitate_lignin',
            ins = [self.pump_lignin_slurry.outs[0], acid],
                    )
        self.remove_water = units.SolidsCentrifuge(
            'remove_water',
            ins = self.precipitate_lignin.outs[0],
            outs = ['lignin', 'wash_water'],
            split = {
                'Lignin': 0.99,
                'Water': 0.01,
            }
        )
        self.lignin_pellet = units.SolidsCentrifuge(
            'lignin_pellet',
            ins=self.remove_water.outs[0],
            outs=('waste_water','lignin_cake'),
            split={
                'Lignin':0.01,
                },

            solids=('Lignin','Ash','Solids')
        )

        self.transport_lignin = units.ConveyingBelt(
            'transport_lignin',
            ins = self.lignin_pellet.outs[1],
        )
        self.store_lignin = units.StorageTank(
            'store_lignin',
            ins = self.transport_lignin.outs[0],
            tau = 24,
            vessel_material = 'Carbon steel',
            
        )
        self.precipitated_lignin = self.store_lignin.outs[0]
        self.pulp_cellulose = self.separate_cellulose.outs[0]
        
lignin = LigninSection(hemi.solids, alkali, acid, dilution_water)

class CelluloseSection:
    def __init__(self, feed, dilution_water):

        self.washing_pulp = units.MixTank(
            'washing_pulp',
            ins=[feed, dilution_water],
        )

        self.washed_pulp = units.SolidsCentrifuge(
            'washed_pulp',
            ins=self.washing_pulp.outs[0],
            outs=('wash_water', 'cellulose_pulp'),
            split={
                'Water': 0.99,
                'Cellulose': 0.01,
            },
        )

        self.transport_cellulose_pulp = units.ConveyingBelt(
            'transport_cellulose_pulp',
            ins=self.washed_pulp.outs[1],
        )

        self.store_cellulose = units.StorageTank(
            'store_cellulose',
            ins=self.transport_cellulose_pulp.outs[0],
            tau=24,
            vessel_material='Carbon steel',
        )

        self.cellulose = self.store_cellulose.outs[0]

cellulose = CelluloseSection(lignin.pulp_cellulose, dilution_water)
cellulose_product = cellulose.cellulose
system = bst.main_flowsheet.create_system('rice_straw_system')

system.converge_method = 'wegstein'
system.maxiter = 50
system.molar_tolerance = 1e-3

system.simulate()

g = bst.constants.g
titer = 0.0324
theta_O2 = 0.2
kW_per_m3 = 0.2955
feed_flow = 100
T_operation = 310
sugar_conc = 0.2
yield_pigment = 0.5

# define feed/streams

# product streams
broth = bst.Stream()
vent = bst.Stream(phase = 'g')
product = bst.MultiStream.from_streams([vent, broth])
air = bst.Stream(
    'air',
    O2=1,
    N2=79/21,
    units='kmol/hr',
    T=T_operation,
    P=101325,
    phase='g',
)
# reactions associated with fermentation and production

cellulose_glucose_conversion = bst.Reaction(
    'Cellulose -> Glucose',
    reactant = 'Cellulose',
    X = 0.5,
    correct_atomic_balance = True,
)
saccharification_enzyme = bst.Stream(
    'saccharification_enzyme',
    Cellulase = 0.015,
    BetaGlucanase = 0.0079,
    Water = 1,
    phase = 'l',
    price = ((price_chemical['Cellulase']*0.015 + price_chemical['BetaGlucanase']*0.0079 + price_chemical['Water']*1))/1.029
)
glucose_conversion = units.SinglePhaseReactor(
    'glucose_conversion',
    ins = [cellulose_product, saccharification_enzyme],
    outs = ('glucose_slurry'),
    tau = 1,
    T = 310, P = 101325,
    reactions = cellulose_glucose_conversion,
    batch = True,
)
yeast_extract = bst.Stream(
    'yeast_extract',
    YeastExtract = 1,
    Water = 99,
    phase = 'l',
    units = 'kg/hr',
    price = ((price_chemical['YeastExtract']*1 + price_chemical['Water']*99))/100
)
glucose_conversion.simulate()
feed = glucose_conversion.outs[0]
Yp = 0.00219
Yb = 0.3333
production_canthaxanthin = bst.Reaction(
    'Glucose -> Canthaxanthin',
    reactant= 'Glucose',
    X = 1,
    #correct_atomic_balance= True,
)
production_canthaxanthin.product_yield(
    'Canthaxanthin', basis = 'wt',
    product_yield= Yp,
)

growth_biomass = bst.Reaction(
    'Glucose -> Biomass',
    reactant= 'Glucose',
    X = 1,
    #correct_atomic_balance= True,
)

growth_biomass.product_yield(
    'Biomass', basis = 'wt',
    product_yield= Yp/Yb
)
respiration_biomass = bst.Reaction(
    'Glucose + O2 -> H2O + CO2',
    reactant = 'Glucose',
    X = 1. - growth_biomass.X,
    #correct_atomic_balance = True
)
fermentation_canthaxanthin = bst.ReactionSystem(
        bst.ParallelReaction([production_canthaxanthin, growth_biomass]),
        respiration_biomass
    )

# bioreactor sizing and design heuristics using bioreactor object so that biosteam calculates the requirements

vessel_radius = 1
V_max = 10000
conversion_efficiency = 0.9
working_volume = 7000
tau_reaction = 72
tau_cleanup = 12
tau_loading = 12
nue = feed.F_vol
V_total = nue*(tau_loading + tau_cleanup + tau_reaction)/working_volume
N_reactor = ceil(V_total/V_max)
V_reactor = V_total/N_reactor
diameter_vessel = (4*V_reactor/pi/vessel_radius)**(1/3)
height_vessel = diameter_vessel*vessel_radius

# titer specification based on dilution water and air flow rate

T = 32 + 273.15

air = bst.Stream(
        O2=21, N2=79, units='kmol/hr',
        T=T_operation,
        phase='g',
    )
vent = bst.Stream(phase='g')
broth = bst.Stream()
product = bst.MultiStream.from_streams([vent, broth])
product.T = T_operation

def objective(F_water):

        feed.imol['Water'] = F_water

        # Start with fresh feed
        broth.copy_like(feed)

        # Determine the O2 requirement from the reaction stoichiometry
        test_broth = broth.copy()
        fermentation_canthaxanthin.force_reaction(test_broth)

        required_O2 = max(0, -test_broth.imol['O2'])

        air.imol['O2', 'N2'] = [
            required_O2,
            required_O2 * 79 / 21
        ]

        # Fresh broth + air
        broth.mix_from(
            [feed, air],
            energy_balance=False
        )

        # React ONLY ONCE
        fermentation_canthaxanthin(broth)

        vent.empty()
        aeration.vent_broth(vent, broth)

        actual_titer = (
            broth.imass['Canthaxanthin'] / broth.F_vol
        )

        return actual_titer - titer

flx.aitken_secant(objective, feed.imol['Water']) # Solve objective function

    # dissolved oxygen calculations
OUR = -broth.imol['O2']
length_of_filled_vessel = height_vessel*working_volume
air.P = g*broth.rho*length_of_filled_vessel+101325
vent.P = 101325
def objective(air_flow):
        air.set_flow([air_flow*0.21, air_flow*0.79], 'mol/s', ['O2', 'N2'])
        vent.empty()
        broth.mix_from([feed, air], energy_balance = False)
        fermentation_canthaxanthin(broth)

        aeration.vent_broth(vent, broth)
        V_reactive = V_reactor*working_volume
        fraction_operating = tau_reaction/(tau_loading + tau_cleanup + tau_reaction)
        agitation_power = 1e3*kW_per_m3*V_reactive
        F = air.get_total_flow('m3/s')/N_reactor/fraction_operating
        r = 0.5*diameter_vessel
        area = pi*r*r
        superficial_gas_flow = U=F/area
        kLa = aeration.kLa_stirred_Riet(
            agitation_power,V_reactive,U
        )
        P_O2_air = air.get_property('P', 'bar')*air.imol['O2']/air.F_mol
        P_O2_vent = vent.get_property('P', 'bar')*vent.imol['O2']/vent.F_mol
        C_O2_sat_air = aeration.C_O2_L(T_operation, P_O2_air)
        C_O2_sat_vent = aeration.C_O2_L(T_operation, P_O2_vent)
        LMDF = aeration.log_mean_driving_force(C_O2_sat_vent, C_O2_sat_air, theta_O2*C_O2_sat_vent, theta_O2*C_O2_sat_air)
        OTR = kLa*LMDF*broth.rho*V_total*fraction_operating
        return OUR-OTR

minimum_air_flow_rate = OUR/0.21
maximum_air_flow_rate = 10*minimum_air_flow_rate

    # bioreactor object specification

bioreactor = bst.AeratedBioreactor(
        ins = [feed, air, yeast_extract, heated_corn_slurry.outs[0]],
        outs = ('vent', 'broth'),
        reactions = fermentation_canthaxanthin,
        T = T_operation,
        P = 101325,
        V_wf = conversion_efficiency,
        V_max = V_max,
        tau = tau_reaction,
        tau_0 = tau_cleanup,
        loading_time = tau_loading,
        length_to_diameter = vessel_radius,
        method = 'Riet',
        design = 'Stirred tank',
        heat_exchanger_configuration = 'jacketed',
        kW_per_m3 = kW_per_m3,
        optimize_power = False,
    )
# Fresh ethanol make-up
ethanol_stream = bst.Stream(
    'ethanol_stream',
    Ethanol=0.9,
    units='kg/hr',
    phase='l',
    price=price_chemical['Ethanol']
)

# Recycle stream: provide a small initial guess for convergence
recycle_ethanol = bst.Stream(
    'recycle_ethanol',
    Ethanol=1,
    units='kg/hr',
    phase='l'
)

# First centrifuge
biomass_pellet = bst.SolidsCentrifuge(
    'biomass_pellet',
    ins=bioreactor.outs[1],
    outs=('biomass_with_product', 'effluent'),
    split={
        'Biomass': 0.99,
        'Canthaxanthin': 0.99,
        'Water': 0.1,
        'Glucose': 0.0,
    },
)

# Ethanol extraction
ethanol_extraction = bst.MixTank(
    'ethanol_extraction',
    ins=(
        biomass_pellet.outs[0],
        ethanol_stream,
        recycle_ethanol
    ),
    outs='ethanol_slurry',
    tau=0.4,
)

# Second centrifuge
canthaxanthin_ethanol_slurry = bst.SolidsCentrifuge(
    'canthaxanthin_ethanol_slurry',
    ins=ethanol_extraction.outs[0],
    outs=('biomass', 'dissolved_product'),
    split={
        'Biomass': 0.99,
        'Water': 0.99,
        'Canthaxanthin': 0.01,
        'Ethanol': 0.01,
    },
    moisture_content=None,
)

flash = bst.units.Flash(
    'flash',
    ins=canthaxanthin_ethanol_slurry.outs[1],
    outs=('ethanol_vapor', 'canthaxanthin_liquor'),
    T=333.15,
    P=10000,
)

condenser = bst.units.HXutility(
    'condenser',
    ins=flash.outs[0],
    outs='recovered_ethanol',
    T=278.15,
    rigorous=True,
)

ethanol_pump = bst.units.Pump(
    'ethanol_pump',
    ins=condenser.outs[0],
    outs=recycle_ethanol,
    P=101325,
)

# Crystallization
crystallizer = bst.units.BatchCrystallizer(
    'crystallizer',
    ins=flash.outs[1],
    outs='canthaxanthin_crystals',
    N=2,
    tau=8,
)

# Final product
pigment = crystallizer.outs[0]

system = bst.main_flowsheet.create_system('canthaxanthin Fermentation')

system.converge_method = 'fixed-point'
system.maxiter = 1500
system.molar_tolerance = 0.2
system.simulate()
system.diagram(kind = 'thorough', format = 'png')

# techno-economic assessment and expenditure estimation

class MyTEA(bst.TEA):
    def _FOC(self, FCI):
        return 0.15 * FCI 
tea = MyTEA(
    system=system,
    IRR=0.15,
    duration=(2025, 2045),
    depreciation='MACRS7',
    income_tax=0.30,
    operating_days=330,
    lang_factor=1.5,
    construction_schedule=(0.4, 0.6),
    startup_months=6,
    startup_FOCfrac=1.0,
    startup_VOCfrac=0.75,
    startup_salesfrac=0.5,
    WC_over_FCI=0.05,
    finance_interest=0.08,
    finance_years=10,
    finance_fraction=0.4,
)

msp_stream = tea.solve_price(pigment)

canthaxanthin_mass = pigment.imass['Canthaxanthin']

if canthaxanthin_mass > 0:
    msp_canthaxanthin = (
        msp_stream * pigment.F_mass / canthaxanthin_mass
    )

    print("MSP of total outlet stream:", msp_stream, "$/kg")
    print("MSP of pure canthaxanthin:", msp_canthaxanthin, "$/kg")
else:
    print("ERROR: No canthaxanthin in the product stream.")
    print("Pure canthaxanthin MSP cannot be calculated.")

annual_mass={}

# Calculate the minimum selling price
msp = tea.solve_price(pigment)

pigment.price = msp

print("\n===== TEA STATE =====")
print("FCI:", tea.FCI)
print("TCI:", tea.TCI)
print("AOC:", tea.AOC)
print("Material cost:", tea.material_cost)
print("Utility cost:", tea.utility_cost)
cf = tea.get_cashflow_table()
annual_mass['Canthaxanthin'] = (pigment.F_mass * 24 * tea.operating_days)

print(system.products)

print("\n===== TEA SUMMARY =====")

print(f"FCI                 : {tea.FCI:,.2f}")
print(f"TCI                 : {tea.TCI:,.2f}")
print(f"AOC (Total OPEX)    : {tea.AOC:,.2f} $/yr")
print(f"Utility Cost        : {tea.utility_cost:,.2f} $/yr")
print(f"Material Cost       : {tea.material_cost:,.2f} $/yr")
print(f"Sales               : {tea.sales:,.2f} $/yr")

cf = tea.get_cashflow_table()
npv = cf['Net present value (NPV) [MM$]'].sum()

print(f"NPV = {npv:.3f} MM$")

cf = tea.get_cashflow_table()

cum_npv = cf['Cumulative NPV [MM$]']

positive = cum_npv[cum_npv > 0]

if len(positive):
    payback = positive.index[0]
    print(f"Payback year: {payback}")
else:
    print("No payback achieved")
pigment_IRR = tea.solve_IRR()
print(pigment_IRR)
def check_process_state(label):
    print(f"\n===== {label} =====")

    print("Pigment mass flow:", pigment.F_mass, "kg/hr")
    print("Canthaxanthin flow:",
          pigment.imass['Canthaxanthin'], "kg/hr")
    print("Pigment price:", pigment.price, "$/kg")

    print("Ethanol recycle:",
          recycle_ethanol.imass['Ethanol'], "kg/hr")

    print("FCI:", tea.FCI)
    print("AOC:", tea.AOC)
    print("Material cost:", tea.material_cost)
    print("Utility cost:", tea.utility_cost)

    print("MSP:", tea.solve_price(pigment))
def print_material_stream_prices(label):

    print(f"\n===== {label} =====")

    streams = [
        rice_straw,
        dilution_water,
        acid,
        alkali,
        bleaching_agent,
        corn_meal,
        saccharification_enzyme,
        yeast_extract,
        ethanol_stream,
    ]

    for s in streams:
        print(
            f"{s.ID:25s} "
            f"Flow = {s.F_mass:12.4f} kg/hr | "
            f"Price = {s.price:10.5f} $/kg | "
            f"Cost = {s.cost:12.4f} $/hr"
        )
from chaospy import distributions as shape
from warnings import filterwarnings;

model = bst.Model(system)
@model.indicator(units= 'USD/kg')
def MSP():
    return tea.solve_price(pigment)
@model.indicator(units ='10^6*USD')
def TCI():
    return tea.TCI/1e6

@model.indicator(units = '%')
def IRR():
    return tea.solve_IRR()*100
@model.indicator(units = '$')
def NPV():
    return tea.NPV
@model.indicator(units = '$/yr')
def AOC():
    return tea.AOC
@model.indicator(units = '$')
def FCI():
    return tea.FCI

# ============================================================
# BASELINE PARAMETERS
# ============================================================

RICE_STRAW_BASELINE = 1000.0
RICE_STRAW_PRICE_BASELINE = 0.22

HYDROLYSIS_BASELINE = 0.50

YP_BASELINE = 0.00219
YB_BASELINE = 0.333

ETHANOL_FLOW_BASELINE = 0.9

WATER_PRICE_BASELINE = 0.10
CELLULASE_PRICE_BASELINE = 20.0
BETA_GLUCANASE_PRICE_BASELINE = 15.0
ETHANOL_PRICE_BASELINE = 2.00

# ============================================================
# UPDATE FUNCTIONS
# ============================================================

def update_solution_prices():

    streams = [
        acid,
        alkali,
        saccharification_enzyme,
        yeast_extract,
        corn_meal
    ]

    for stream in streams:
        total_cost = 0.0

        for chemical in stream.chemicals:
            chemical_ID = chemical.ID

            if chemical_ID in price_chemical:
                total_cost += (
                    stream.imass[chemical_ID]
                    * price_chemical[chemical_ID]
                )

        if stream.F_mass > 0:
            stream.price = total_cost / stream.F_mass


# ============================================================
# RICE STRAW FEED PARAMETERS
# ============================================================

@model.parameter(
    element='Rice straw feed',
    units='kg/hr',
    bounds=(950.0, 1050.0),
    baseline=RICE_STRAW_BASELINE,
    distribution='triangular',
)
def set_rice_straw_feed(flow):
    rice_straw.F_mass = flow


@model.parameter(
    element='Rice straw price',
    units='$/kg',
    bounds=(0.18, 0.28),
    baseline=RICE_STRAW_PRICE_BASELINE,
    distribution='triangular',
)
def set_rice_straw_price(price):
    rice_straw.price = price


# ============================================================
# CELLULOSE HYDROLYSIS PARAMETERS
# ============================================================

@model.parameter(
    element='Cellulose hydrolysis conversion',
    units='fraction',
    bounds=(0.40, 0.60),
    baseline=HYDROLYSIS_BASELINE,
    distribution='triangular',
)
def set_hydrolysis_conversion(x):
    # Replace cellulose_glucose_conversion with the actual
    # Reaction object used in your hydrolysis reactor.
    cellulose_glucose_conversion.X = x


# ============================================================
# ENZYME PRICE PARAMETERS
# ============================================================

@model.parameter(
    element='Cellulase price',
    units='$/kg',
    bounds=(16.0, 24.0),
    baseline=CELLULASE_PRICE_BASELINE,
    distribution='triangular',
)
def set_cellulase_price(price):
    price_chemical['Cellulase'] = price
    update_solution_prices()


@model.parameter(
    element='Beta-glucanase price',
    units='$/kg',
    bounds=(12.0, 18.0),
    baseline=BETA_GLUCANASE_PRICE_BASELINE,
    distribution='triangular',
)
def set_beta_glucanase_price(price):
    price_chemical['BetaGlucanase'] = price
    update_solution_prices()


# ============================================================
# WATER PRICE
# ============================================================

@model.parameter(
    element='Water price',
    units='$/kg',
    bounds=(0.08, 0.12),
    baseline=WATER_PRICE_BASELINE,
    distribution='triangular',
)
def set_water_price(price):
    price_chemical['Water'] = price
    update_solution_prices()


# ============================================================
# FERMENTATION PARAMETERS
# ============================================================

@model.parameter(
    element='Canthaxanthin yield',
    units='kg/kg glucose',
    bounds=(0.0012, 0.0028),
    baseline=YP_BASELINE,
    distribution='triangular',
    coupled=True,
)
def set_canthaxanthin_yield(y):
    global Yp
    Yp = y

    production_canthaxanthin.product_yield(
        'Canthaxanthin',
        basis='wt',
        product_yield=Yp
    )

    growth_biomass.product_yield(
        'Biomass',
        basis='wt',
        product_yield=Yp / Yb
    )

    respiration_biomass.X = 1.0 - growth_biomass.X


@model.parameter(
    element='Biomass-yield denominator (Yb)',
    units='dimensionless',
    bounds=(0.2552, 0.4828),
    baseline=YB_BASELINE,
    distribution='triangular',
    coupled=True,
)
def set_biomass_yield(yb):
    global Yb
    Yb = yb

    growth_biomass.product_yield(
        'Biomass',
        basis='wt',
        product_yield=Yp / Yb
    )

    respiration_biomass.X = 1.0 - growth_biomass.X


# ============================================================
# ETHANOL PARAMETERS
# ============================================================

@model.parameter(
    element='Ethanol flow',
    units='kg/hr',
    bounds=(0.72, 1.08),
    baseline=ETHANOL_FLOW_BASELINE,
    distribution='triangular',
)
def set_ethanol_flow(flow):
    ethanol_stream.imass['Ethanol'] = flow


@model.parameter(
    element='Ethanol price',
    units='$/kg',
    bounds=(1.60, 2.40),
    baseline=ETHANOL_PRICE_BASELINE,
    distribution='triangular',
)
def set_ethanol_price(price):
    price_chemical['Ethanol'] = price
    ethanol_stream.price = price


# ============================================================
# UTILITY PARAMETERS
# ============================================================

@model.parameter(
    element='Electricity price',
    units='$/kWh',
    bounds=(0.060, 0.090),
    baseline=0.075,
    distribution='triangular',
)
def set_electricity_price(price):
    bst.settings.electricity_price = price


@model.parameter(
    element='LP steam price',
    units='$/kg',
    bounds=(1.20, 1.80),
    baseline=1.50,
    distribution='triangular',
)
def set_steam_price(price):
    steam_utility.regeneration_price = price
# ============================================================
# RESET MODEL TO BASELINE CONDITIONS
# ============================================================

set_rice_straw_feed(RICE_STRAW_BASELINE)
set_rice_straw_price(RICE_STRAW_PRICE_BASELINE)

set_hydrolysis_conversion(HYDROLYSIS_BASELINE)

set_canthaxanthin_yield(YP_BASELINE)
set_biomass_yield(YB_BASELINE)

set_cellulase_price(CELLULASE_PRICE_BASELINE)
set_beta_glucanase_price(BETA_GLUCANASE_PRICE_BASELINE)
set_water_price(WATER_PRICE_BASELINE)

set_ethanol_flow(ETHANOL_FLOW_BASELINE)
set_ethanol_price(ETHANOL_PRICE_BASELINE)

set_electricity_price(0.075)
set_steam_price(1.50)
check_process_state("INITIAL SIMULATION")
print_material_stream_prices("BEFORE BASELINE RESET")

# Re-simulate the process
system.simulate()
check_process_state("BASELINE SIMULATION")
print_material_stream_prices("AFTER BASELINE RESET")
# Calculate deterministic baseline MSP
baseline_msp = tea.solve_price(pigment)

print("Deterministic baseline MSP:", baseline_msp)
np.random.seed(1234)
samples = model.sample(N =10, rule = 'L')
model.load_samples(samples, sort = True)
model.evaluate()
results = model.table.copy()
results

#results.to_excel('biofilm_monte_carlo_2_kg_flow_rate.xlsx')

# montecarlo plots and uncertainty analysis

format_units = tmo.units_of_measure.format_units
ylabel = f"MSP [{format_units('USD/kg')}]"
xlabel = f"TCI [{format_units('10^6*USD')}]"
def plot_uncertainty(table): # This function will be useful later
    fig, ax, axes = bst.plots.plot_kde(
        y=table[MSP.index],
        x=table[TCI.index],
        ylabel=ylabel,
        xlabel=xlabel,
        aspect_ratio=1.1,
    )
plot_uncertainty(model.table)

msp = model.table['-', 'MSP [USD/kg]']

print("Mean MSP:", msp.mean())
print("Median MSP:", msp.median())
print("Minimum MSP:", msp.min())
print("Maximum MSP:", msp.max())
print("Standard deviation:", msp.std())

print("\n===== MONTE CARLO STATISTICS =====")
msp = model.table['-', 'MSP [USD/kg]']

print("Mean:", msp.mean())
print("Median:", msp.median())
print("Minimum:", msp.min())
print("Maximum:", msp.max())
print("Standard deviation:", msp.std())
plt.figure(figsize=(8, 5))

plt.hist(
    msp,
    bins=300,
    density=True,
    edgecolor='black'
)

plt.axvline(
    msp.mean(),
    linestyle='--',
    label=f'Mean = {msp.mean():.2f}'
)

plt.xlabel('MSP [USD/kg]')
plt.ylabel('Probability density')
plt.title('Monte Carlo Distribution of MSP')
plt.legend()
plt.show()

# Spearman correlation plots 

print('\n MSP sensitivity\n')
df_rho, df_p = model.spearman_r()
print('\n Rho values\n', df_rho['-', 'MSP [USD/kg]'])
print('\n P values\n', df_p['-', 'MSP [USD/kg]'])
bst.plots.plot_spearman_1d(df_rho['-', 'MSP [USD/kg]'], index = [i.describe() for i in model.parameters], name = 'MSP [USD/kg]')
print('\n AOC sensitivity\n')
df_rho, df_p = model.spearman_r()
print('\n Rho values\n', df_rho['-', 'AOC [$/yr]'])
print('\n P values\n', df_p['-', 'AOC [$/yr]'])
bst.plots.plot_spearman_1d(df_rho['-', 'AOC [$/yr]'], index = [i.describe() for i in model.parameters], name = 'AOC [$/yr]')
print('\n NPV sensitivity\n')
df_rho, df_p = model.spearman_r()
print('\n Rho values\n', df_rho['-', 'NPV [$]'])
print('\n P values\n', df_p['-', 'NPV [$]'])
bst.plots.plot_spearman_1d(df_rho['-', 'NPV [$]'], index = [i.describe() for i in model.parameters], name = 'NPV [$]')
print('\n TCI sensitivity\n')
df_rho, df_p = model.spearman_r()
print('\n Rho values\n', df_rho['-', 'TCI [10^6*USD]'])
print('\n P values\n', df_p['-', 'TCI [10^6*USD]'])
bst.plots.plot_spearman_1d(df_rho['-', 'TCI [10^6*USD]'], index = [i.describe() for i in model.parameters], name = 'TCI [10^6*USD]')

# Single point sensitivity plots
baseline, lower, upper = model.single_point_sensitivity()
def plot_sps(metric, name, scale=1):

    metric_index = metric.index

    index = [
        i.describe(distribution=False)
        for i in model.parameters
    ]

    bst.plots.plot_single_point_sensitivity(
        scale * baseline[metric_index],
        scale * lower[metric_index],
        scale * upper[metric_index],
        name=name,
        index=index
    )

plot_sps(
    MSP,
    'MSP [USD/kg]',
    scale=1
)
plot_sps(
    TCI,
    'TCI [10^6*USD]',
    scale = 1
)
plot_sps(
    AOC,
    'AOC [$/yr]',
)
plot_sps(
    NPV,
    'NPV [$]',
    scale = 1
)

