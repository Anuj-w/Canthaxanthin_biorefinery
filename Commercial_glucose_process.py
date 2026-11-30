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
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import train_test_split
from sklearn.metrics import (
    r2_score,
    mean_absolute_error,
    mean_squared_error
)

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

    # Product

    Canthaxanthin = add_chemical(
        'Canthaxanthin',
        search_db=False,
        phase='s',
        formula='C40H52O2',
        default=True,
    )

    # Enzymes: lumped protein representation

    Beta_Glucanase = add_chemical(
        'Beta_Glucanase',
        search_db=False,
        phase='l',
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

price_chemical = {
        'Water':0.1,
        'YeastExtract': 3,
        'H2SO4':2,
        'Cellulase': 20,
        'Beta_Glucanase': 15,
        'H2O2':0.1,
        'NaOH':1.66,
        'Steam':2,
        'Ethanol':2,
        'O2': 0.1,
        'N2': 0.1,
        'CO2': 0.1,
        'AceticAcid': 1,
        'SodiumAcetate': 1,
        'Glucose': 0.5,
}
yeast_extract = bst.Stream(
    'yeast_extract',
    YeastExtract = 10,
    Water = 990,
    phase = 'l',
    units = 'kg/hr',
    price = (price_chemical['YeastExtract']*10 + price_chemical['Water']*990)/1000
)
commercial_glucose = bst.Stream(
    'commercial_glucose',
    Glucose = 1000,
    Water = 9000,
    phase = 'l',
    units = 'kg/hr',
    price = (price_chemical['Glucose']*100 + price_chemical['Water']*900)/1000,
)
chemicals = bst.settings.chemicals
g = bst.constants.g
titer = 0.5
theta_O2 = 0.5
kW_per_m3 = 0.2955
feed_flow = 100
T_operation = 303
sugar_conc = 0.1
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

feed = commercial_glucose
Yp = 0.009
Yb = 0.569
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
V_max = 100000
conversion_efficiency = 0.9
working_volume = 70000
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
print(N_reactor)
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
        print("\n========== FEED BEFORE REACTION ==========")

        for chemical in ['Glucose', 'Water', 'O2', 'N2']:
            print(
                f"{chemical}: "
                f"{broth.imol[chemical]:.6f} kmol/hr"
            )

        test_broth = broth.copy()

        try:
            fermentation_canthaxanthin(test_broth)
            print("\nReaction completed successfully.")

        except Exception as e:
            print("\nReaction failed:", repr(e))
            print("Available water:", broth.imol['Water'])
            raise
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
        ins = [feed, air, yeast_extract],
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
def print_cost_diagnostics(label):

    system.simulate()

    print(f"\n========== {label} ==========")

    print("\n--- TEA COSTS ---")
    print("Material cost:", tea.material_cost)
    print("Utility cost:", tea.utility_cost)
    print("AOC:", tea.AOC)
    print("FCI:", tea.FCI)
    print("TCI:", tea.TCI)

    print("\n--- FEED STREAMS ---")

    for stream in [
        commercial_glucose,
        yeast_extract,
        ethanol_stream
    ]:
        print(
            stream.ID,
            "Mass flow:", stream.F_mass,
            "Price:", stream.price,
            "Cost:", stream.cost
        )

    print("\n--- PRODUCT ---")
    print("Product mass:", pigment.F_mass)
    print("Canthaxanthin:", pigment.imass['Canthaxanthin'])

    print("\n--- RECYCLE ---")
    print("Fresh ethanol:",
          ethanol_stream.imass['Ethanol'])

    print("Recycled ethanol:",
          recycle_ethanol.imass['Ethanol'])

    print("\n--- REACTION CONVERSIONS ---")
    print("Pigment reaction:", production_canthaxanthin.X)
    print("Biomass reaction:", growth_biomass.X)
    print("Respiration reaction:", respiration_biomass.X)
recycle_streams = [
    ("Flash ethanol vapor", flash.outs[0]),
    ("Flash canthaxanthin liquor", flash.outs[1]),
    ("Condenser outlet", condenser.outs[0]),
    ("Pump outlet", ethanol_pump.outs[0]),
    ("Recycle ethanol", recycle_ethanol),
    ("Fresh ethanol", ethanol_stream),
    ("Total extraction feed", ethanol_extraction.outs[0]),
]

for name, stream in recycle_streams:
    print(f"\n===== {name} =====")
    print(f"Mass flow: {stream.F_mass:.4f} kg/hr")
    print(f"Ethanol: {stream.imass['Ethanol']:.4f} kg/hr")
    print(f"Water: {stream.imass['Water']:.4f} kg/hr")
    print(f"Temperature: {stream.T:.2f} K")
    print(f"Pressure: {stream.P:.2f} Pa")
    print(f"Phase: {stream.phase}")


print_cost_diagnostics("Initial deterministic simulation")
print(equipment_df.to_string(index=False))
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

print(f"Minimum selling price: ${msp:.4f}/kg")

# Assign the calculated price to the product stream
pigment.price = msp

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
print("\n===== REACTION STATE =====")

print("Canthaxanthin reaction X:",
      production_canthaxanthin.X)

print("Biomass reaction X:",
      growth_biomass.X)

print("Respiration reaction X:",
      respiration_biomass.X)

print("Biomass product yield:",
      Yp / Yb)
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


GLUCOSE_BASELINE = 100.0
WATER_TO_GLUCOSE_RATIO = 9.0  # preserves the 10 wt% glucose feed solution
YP_BASELINE = 0.009
YB_BASELINE = 0.569
ETHANOL_FLOW_BASELINE = 0.9


def update_commercial_glucose_price():
    glucose_cost = commercial_glucose.imass['Glucose'] * price_chemical['Glucose']
    water_cost = commercial_glucose.imass['Water'] * price_chemical['Water']
    total_cost = glucose_cost + water_cost
    commercial_glucose.price = total_cost / commercial_glucose.F_mass


# Glucose feed varies around the deterministic process scale, not 8-15 kg/h.
@model.parameter(
    element='Glucose feed',
    units='kg/hr',
    bounds=(98.0, 102.0),
    baseline=GLUCOSE_BASELINE,
    distribution='triangular',
)
def commercial_glucose_feed(flow):
    commercial_glucose.imass['Glucose'] = flow
    # Preserve the baseline feed concentration (1000 glucose + 9000 water).
    commercial_glucose.imass['Water'] = WATER_TO_GLUCOSE_RATIO * flow
    update_commercial_glucose_price()


@model.parameter(
    element='Glucose price',
    units='$/kg',
    bounds=(0.40, 0.60),
    baseline=0.50,
    distribution='triangular',
)
def commercial_glucose_pricing(price):
    price_chemical['Glucose'] = price
    update_commercial_glucose_price()


@model.parameter(
    element='Water price',
    units='$/kg',
    bounds=(0.08, 0.12),
    baseline=0.1,
    distribution='triangular',
)
def set_water_price(price):
    price_chemical['Water'] = price
    update_commercial_glucose_price()


@model.parameter(
    element='Canthaxanthin yield',
    units='kg/kg glucose',
    bounds=(0.0072, 0.0108),
    baseline=YP_BASELINE,
    distribution='triangular',
    coupled=True,
)
def set_canthaxanthin_yield(y):
    global Yp
    Yp = y
    production_canthaxanthin.product_yield(
        'Canthaxanthin', basis='wt', product_yield=Yp
    )
    # Keep the biomass reaction's existing Yp/Yb relationship synchronized.
    growth_biomass.product_yield(
        'Biomass', basis='wt', product_yield=Yp / Yb
    )


@model.parameter(
    element='Biomass-yield denominator (Yb)',
    units='dimensionless',
    bounds=(0.4552, 0.6828),
    baseline=YB_BASELINE,
    distribution='triangular',
    coupled=True,
)
def set_biomass_yield(yb):
    global Yb
    Yb = yb
    growth_biomass.product_yield(
        'Biomass', basis='wt', product_yield=Yp / Yb
    )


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
    baseline=2.00,
    distribution='triangular',
)
def set_ethanol_price(price):
    price_chemical['Ethanol'] = price
    ethanol_stream.price = price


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

# ==========================================
# RESET MODEL TO BASELINE CONDITIONS
# ==========================================

commercial_glucose_feed(GLUCOSE_BASELINE)
commercial_glucose_pricing(0.50)
set_water_price(0.10)

# Restore the intended fermentation yields
set_canthaxanthin_yield(YP_BASELINE)
set_biomass_yield(YB_BASELINE)

# Restore ethanol conditions
set_ethanol_flow(ETHANOL_FLOW_BASELINE)
set_ethanol_price(2.00)

# Restore utility prices
set_electricity_price(0.075)
set_steam_price(1.50)

# Verify reaction yields
print("Canthaxanthin yield:", Yp)
print("Biomass yield denominator:", Yb)
print("Biomass reaction yield:", Yp / Yb)

# Simulate at baseline
system.simulate()
def print_cost_diagnostics(label):

    system.simulate()

    print(f"\n========== {label} ==========")

    print("\n--- TEA COSTS ---")
    print("Material cost:", tea.material_cost)
    print("Utility cost:", tea.utility_cost)
    print("AOC:", tea.AOC)
    print("FCI:", tea.FCI)
    print("TCI:", tea.TCI)

    print("\n--- FEED STREAMS ---")

    for stream in [
        commercial_glucose,
        yeast_extract,
        ethanol_stream
    ]:
        print(
            stream.ID,
            "Mass flow:", stream.F_mass,
            "Price:", stream.price,
            "Cost:", stream.cost
        )

    print("\n--- PRODUCT ---")
    print("Product mass:", pigment.F_mass)
    print("Canthaxanthin:", pigment.imass['Canthaxanthin'])

    print("\n--- RECYCLE ---")
    print("Fresh ethanol:",
          ethanol_stream.imass['Ethanol'])

    print("Recycled ethanol:",
          recycle_ethanol.imass['Ethanol'])

    print("\n--- REACTION CONVERSIONS ---")
    print("Pigment reaction:", production_canthaxanthin.X)
    print("Biomass reaction:", growth_biomass.X)
    print("Respiration reaction:", respiration_biomass.X)

print_cost_diagnostics("Initial deterministic simulation")

# Calculate baseline TEA
baseline_msp = tea.solve_price(pigment)

print("\n===== CORRECTED BASELINE =====")
print("Baseline MSP:", baseline_msp)
print("Canthaxanthin production:",
      pigment.imass['Canthaxanthin'], "kg/hr")
print("Total product flow:", pigment.F_mass, "kg/hr")
print("Fresh ethanol:", ethanol_stream.imass['Ethanol'], "kg/hr")
print("Recycled ethanol:", recycle_ethanol.imass['Ethanol'], "kg/hr")
print("Annual operating cost:", tea.AOC)
print("\n===== REACTION STATE =====")

print("Canthaxanthin reaction X:",
      production_canthaxanthin.X)

print("Biomass reaction X:",
      growth_biomass.X)

print("Respiration reaction X:",
      respiration_biomass.X)

print("Biomass product yield:",
      Yp / Yb)
np.random.seed(1234)
samples = model.sample(N =1000, rule = 'L')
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
