#=
    Test that kinetic laws are correctly converted to Catalyst mass action reactions when
    they are on mass action form, and are otherwise used as written. In particular, for
    reactions with a reactant stoichiometry larger than one, the jump propensity must be
    correct (issue #180), as Catalyst for such reactions uses different species factors
    in ODE (A^2/2) and jump (A*(A-1)/2) simulations.
=#

using Catalyst, JumpProcesses, OrdinaryDiffEqRosenbrock, SBMLImporter, Symbolics, Test
import SciMLBase

const LAW_STOCHASTIC = """<apply><times/><ci>k</ci><ci>A</ci>
<apply><minus/><ci>A</ci><cn type="integer">1</cn></apply></apply>"""
const LAW_DETERMINISTIC = "<apply><times/><cn>0.5</cn><ci>k</ci><ci>A</ci><ci>A</ci></apply>"
const LAW_NOT_MASSACTION = """<apply><divide/><apply><times/><ci>k</ci><ci>A</ci></apply>
<apply><plus/><cn type="integer">1</cn><ci>A</ci></apply></apply>"""
const LAW_FIRST_ORDER = "<apply><times/><ci>k</ci><ci>A</ci></apply>"
const LAW_ZERO_REAL = "<cn>0</cn>"
const LAW_ZERO_INTEGER = "<cn type=\"integer\">0</cn>"

# A -> B (or 2A -> B) with kinetic law `law` (MathML), and optionally a second reaction
# C -> D with product stoichiometry `cd_stoich` (a non-integer value means Catalyst does
# not use combinatoric rate laws)
function get_sbml(law::String; a_stoich = 2, A0 = 100, cd_stoich = nothing)
    reaction_cd = isnothing(cd_stoich) ? "" : """
        <reaction id="conv" reversible="false">
          <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/></listOfReactants>
          <listOfProducts><speciesReference species="D" stoichiometry="$(cd_stoich)" constant="true"/></listOfProducts>
          <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>C</ci></apply></math></kineticLaw>
        </reaction>"""
    return """<?xml version="1.0" encoding="UTF-8"?>
    <sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
      <model id="test_model">
        <listOfCompartments><compartment id="cell" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
        <listOfSpecies>
          <species id="A" compartment="cell" initialAmount="$(A0)" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="B" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="C" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
          <species id="D" compartment="cell" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        </listOfSpecies>
        <listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>
        <listOfReactions>
          <reaction id="r_ab" reversible="false">
            <listOfReactants><speciesReference species="A" stoichiometry="$(a_stoich)" constant="true"/></listOfReactants>
            <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
            <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">$(law)</math></kineticLaw>
          </reaction>$(reaction_cd)
        </listOfReactions>
      </model>
    </sbml>"""
end

function get_reaction_ab(rn)
    return only(filter(r -> any(s -> isequal(s, rn.A), r.substrates), reactions(rn)))
end

# Evaluate a rate expression for A = a, and k = 1
function evaluate_rate(expr, rn, a)
    value = Symbolics.substitute(expr, Dict(rn.A => a, rn.k => 1.0))
    return Float64(Symbolics.value(value))
end

# ODE and jump rate laws as used by the ReactionSystem
function get_rate_laws(rn, rx)
    combinatoric_ratelaw = Catalyst.get_combinatoric_ratelaws(rn)
    ode = Catalyst.oderatelaw(rx; combinatoric_ratelaw = combinatoric_ratelaw)
    jump = Catalyst.jumpratelaw(rx; combinatoric_ratelaw = combinatoric_ratelaw)
    return ode, jump
end

const A_VALUES = [0.0, 1.0, 3.0, 100.0]

@testset "Stochastic form law, 2A -> B with k*A*(A-1)" begin
    law(a) = a * (a - 1)
    for massaction in [false, true]
        rn, _ = load_SBML(
            get_sbml(LAW_STOCHASTIC); model_as_string = true, massaction = massaction
        )
        rx = get_reaction_ab(rn)
        ode, jump = get_rate_laws(rn, rx)
        # Jump propensity is the kinetic law, as by the SBML standard
        @test all(evaluate_rate(jump, rn, a) ≈ law(a) for a in A_VALUES)
        if massaction
            # Mass action (efficient jumps), but ODE rate is k*A^2 (documented)
            @test Catalyst.ismassaction(rx, rn)
            @test all(evaluate_rate(ode, rn, a) ≈ a^2 for a in A_VALUES)
        else
            # Kinetic law used as written for both ODE and jump simulations
            @test rx.only_use_rate == true
            @test all(evaluate_rate(ode, rn, a) ≈ law(a) for a in A_VALUES)
        end

        # The reaction can never fire with fewer than two A molecules. With a wrong
        # propensity A becomes negative, after which the propensity grows without bound,
        # hence the simulation is stopped at the first negative count
        rn, _ = load_SBML(
            get_sbml(LAW_STOCHASTIC; A0 = 0); model_as_string = true,
            massaction = massaction
        )
        jprob = JumpProblem(rn, get_u0_map(rn), (0.0, 10.0), get_parameter_map(rn))
        stop_if_negative = DiscreteCallback((u, t, integ) -> any(<(0), u), terminate!)
        for _ in 1:20
            sol = solve(jprob, SSAStepper(); callback = stop_if_negative)
            @test sol[rn.A][end] == 0 && sol[rn.B][end] == 0
        end
    end
end

@testset "Deterministic form law, 2A -> B with 0.5*k*A*A" begin
    for massaction in [false, true]
        rn, _ = load_SBML(
            get_sbml(LAW_DETERMINISTIC); model_as_string = true, massaction = massaction
        )
        rx = get_reaction_ab(rn)
        ode, jump = get_rate_laws(rn, rx)
        # Mass action for both flags. ODE rate is the kinetic law, while the jump uses
        # the stochastic counterpart k*A*(A-1)/2
        @test Catalyst.ismassaction(rx, rn)
        @test all(evaluate_rate(ode, rn, a) ≈ 0.5 * a^2 for a in A_VALUES)
        @test all(evaluate_rate(jump, rn, a) ≈ 0.5 * a * (a - 1) for a in A_VALUES)
    end
end

@testset "Law not on mass action form, 2A -> B with k*A/(1+A)" begin
    law(a) = a / (1 + a)
    for massaction in [false, true]
        rn, _ = load_SBML(
            get_sbml(LAW_NOT_MASSACTION); model_as_string = true, massaction = massaction
        )
        rx = get_reaction_ab(rn)
        ode, jump = get_rate_laws(rn, rx)
        @test rx.only_use_rate == true
        @test all(evaluate_rate(ode, rn, a) ≈ law(a) for a in A_VALUES)
        @test all(evaluate_rate(jump, rn, a) ≈ law(a) for a in A_VALUES)
    end
end

@testset "First order law, A -> B with k*A" begin
    for massaction in [false, true]
        rn, _ = load_SBML(
            get_sbml(LAW_FIRST_ORDER; a_stoich = 1); model_as_string = true,
            massaction = massaction
        )
        rx = get_reaction_ab(rn)
        ode, jump = get_rate_laws(rn, rx)
        @test Catalyst.ismassaction(rx, rn)
        @test all(evaluate_rate(ode, rn, a) ≈ a for a in A_VALUES)
        @test all(evaluate_rate(jump, rn, a) ≈ a for a in A_VALUES)
    end
end

# With a non-integer stoichiometry in the model Catalyst does not use combinatoric rate
# laws, which must be accounted for when computing mass action rate constants
@testset "Non-integer stoichiometry in model, 2A -> B with 0.5*k*A*A" begin
    for cd_stoich in ["1", "1.5"]
        rn, _ = load_SBML(
            get_sbml(LAW_DETERMINISTIC; cd_stoich = cd_stoich); model_as_string = true
        )
        @test Catalyst.get_combinatoric_ratelaws(rn) == (cd_stoich == "1")
        rx = get_reaction_ab(rn)
        ode, _ = get_rate_laws(rn, rx)
        @test all(evaluate_rate(ode, rn, a) ≈ 0.5 * a^2 for a in A_VALUES)
    end
end

# A zero kinetic law must give a zero rate, and not 0 / 0 = NaN from dividing the law by the
# ODE rate law when checking for mass action form
@testset "Zero law, 2A -> B with 0" begin
    for law in [LAW_ZERO_REAL, LAW_ZERO_INTEGER], massaction in [false, true]
        rn, _ = load_SBML(get_sbml(law); model_as_string = true, massaction = massaction)
        rx = get_reaction_ab(rn)
        ode, jump = get_rate_laws(rn, rx)
        @test all(evaluate_rate(ode, rn, a) == 0.0 for a in A_VALUES)
        @test all(evaluate_rate(jump, rn, a) == 0.0 for a in A_VALUES)
        oprob = ODEProblem(rn, get_u0_map(rn), (0.0, 10.0), get_parameter_map(rn))
        sol = solve(oprob, Rodas5P())
        @test SciMLBase.successful_retcode(sol)
        @test sol[rn.A][end] == 100.0
    end
end
