using Catalyst, CSV, DataFrames, Downloads, JumpProcesses, SBML, SBMLImporter, SciMLBase,
    StableRNGs, Test

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "testsuite_support.jl"))

# As the scores below are random, a correct simulator will occasionally fail a time point.
# As time points are correlated, a single excursion often spans a few consecutive time
# points, hence up to three failing time points per variable and score are allowed
const MAX_FAILING_TIME_POINTS = 3
# StableRNG gives the same random numbers across Julia versions, hence the same results
const SEED = 1
# The skewed distribution of dsmts-001-03 (case 00003) makes the standard deviation test
# invalid for large t, as its normality assumption does not hold (DSMTS user guide)
const SD_TEST_NOT_APPLICABLE = ["00003"]

function read_settings(settings_url::String)
    settings_str = String(take!(Downloads.download(settings_url, IOBuffer())))
    settings = Dict{String, String}()
    for line in split(settings_str, '\n')
        !occursin(':', line) && continue
        key, value = split(line, ':'; limit = 2)
        settings[strip(key)] = strip(value)
    end
    parse_list(x) = filter(!isempty, String.(strip.(split(x, ','))))
    parse_range(x) = parse.(Float64, split(replace(x, r"\(|\)| " => ""), ","))

    species_test = Symbol.(parse_list(settings["variables"]))
    output = parse_list(settings["output"])
    mean_range = parse_range(settings["meanRange"])
    sd_range = parse_range(settings["sdRange"])
    return species_test, output, mean_range, sd_range
end

# Number of time points where the score (computed from the simulated value x, the expected
# value and the expected standard deviation sigma) is outside the range. If sigma is zero
# the simulated value must equal the expected value
function n_failing_time_points(
        score::Function, x_sim::Vector{Float64}, x_expected::Vector{Float64},
        sigma::Vector{Float64}, range::Vector{Float64}
    )::Int64
    n_failing = 0
    for i in eachindex(x_sim)
        if sigma[i] == 0
            n_failing += !isapprox(x_sim[i], x_expected[i]; atol = 1.0e-8)
            continue
        end
        n_failing += !(range[1] < score(x_sim[i], x_expected[i], sigma[i]) < range[2])
    end
    return n_failing
end

function test_stochastic_testcase(test_case::String; nsolve::Integer = 20000)
    base_url = "https://raw.githubusercontent.com/sbmlteam/sbml-test-suite/master/cases/stochastic/$test_case/$test_case"

    species_test, output, mean_range, sd_range = read_settings(base_url * "-settings.txt")

    _results_url = base_url * "-results.csv"
    _results = String(take!(Downloads.download(_results_url, IOBuffer())))
    results = CSV.read(IOBuffer(_results), DataFrame)
    t_save = "Time" in names(results) ? Float64.(results[!, :Time]) : Float64.(results[!, :time])
    t_save = Vector{Float64}(t_save)
    tmax = maximum(t_save)

    sbml_urls = get_sbml_urls(base_url)

    # To reduce runtime for the most demanding test-case
    if test_case == "00005"
        sbml_urls = [sbml_urls[end]]
    end

    for sbml_url in sbml_urls
        sbml_string = String(take!(Downloads.download(sbml_url, IOBuffer())))

        # If stoichiometryMath occurs we need to convert the SBML file to a level 3 file
        # to properly handle it
        if occursin("stoichiometryMath", sbml_string) == false
            libsbml_model = readSBMLFromString(sbml_string)
        else
            libsbml_model = readSBMLFromString(
                sbml_string,
                doc -> begin
                    set_level_and_version(3, 2)(doc)
                    convert_promotelocals_expandfuns(doc)
                end
            )
        end

        # Some of the test-cases do not follow mass-action kinetics, and do not allow
        # for effcient jump simulations
        if test_case in ["00011"]
            mass_action = false
        else
            mass_action = true
        end
        rn, cb = load_SBML(
            sbml_string, model_as_string = true, massaction = mass_action,
            inline_assignment_rules = false
        )
        u0, ps = get_u0_map(rn), get_parameter_map(rn)
        tspan = (0.0, tmax)
        jprob = JumpProblem(
            rn, u0, tspan, ps; save_positions = (false, false)
        )
        eprob = EnsembleProblem(jprob)
        if test_case != "00033"
            sol = solve(
                eprob, SSAStepper(), EnsembleSerial(), trajectories = nsolve,
                saveat = t_save, callback = cb, rng = StableRNG(SEED)
            )
        else
            sol = solve(
                eprob, FunctionMap(), EnsembleSerial(), trajectories = nsolve,
                saveat = t_save, callback = cb, rng = StableRNG(SEED)
            )
        end

        for to_check in species_test
            to_check_no_whitespace = replace(string(to_check), " " => "")
            i_specie = findfirst(
                x -> x == to_check_no_whitespace,
                replace.(string.(unknowns(jprob.prob.f.sys)), "(t)" => "")
            )
            sim_mean, sim_var = SciMLBase.EnsembleAnalysis.timepoint_meanvar(sol, t_save)
            sim_mean = sim_mean[i_specie, :]
            sim_sd = sqrt.(sim_var[i_specie, :])

            # Scores as defined by the SBML test suite (cases/stochastic/README.md): Z for
            # the mean must be within meanRange, and Y for the standard deviation within
            # sdRange. The expected standard deviation is needed for both scores
            expected_mean = Float64.(results[!, to_check_no_whitespace * "-mean"])
            expected_sd = Float64.(results[!, to_check_no_whitespace * "-sd"])
            @testset "$(basename(sbml_url)) $(to_check_no_whitespace)" begin
                if to_check_no_whitespace * "-mean" in output
                    z_score(x, mu, sigma) = sqrt(nsolve) * (x - mu) / sigma
                    n_failing = n_failing_time_points(
                        z_score, sim_mean, expected_mean, expected_sd, mean_range
                    )
                    @test n_failing ≤ MAX_FAILING_TIME_POINTS
                end
                if to_check_no_whitespace * "-sd" in output &&
                        !(test_case in SD_TEST_NOT_APPLICABLE)
                    y_score(s, sigma, _) = sqrt(nsolve / 2) * (s^2 / sigma^2 - 1)
                    n_failing = n_failing_time_points(
                        y_score, sim_sd, expected_sd, expected_sd, sd_range
                    )
                    @test n_failing ≤ MAX_FAILING_TIME_POINTS
                end
            end
        end
    end
    return nothing
end

cases_not_passing = reduce(vcat, values(get_stochastic_not_pass()))
@testset "Stochastic tests" begin
    for i in 1:39
        @info "Test case $i"
        test_case = repeat("0", 5 - length(string(i))) * string(i)
        test_case in cases_not_passing && continue

        # i = 5 nast test case were many simulations must be run to get a
        # good mean estimate (as amounts are large)
        if i == 5
            test_stochastic_testcase(test_case; nsolve = 70000)
        else
            test_stochastic_testcase(test_case)
        end
    end
end
