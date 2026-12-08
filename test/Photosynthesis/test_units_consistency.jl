#=
Consistency between the plain (C3, C4) and unitful (C3Q, C4Q) versions of the
photosynthesis models.

These tests protect against unit errors such as wrong orders of magnitude in
default parameters (e.g., activation energies given in kJ/mol instead of J/mol)
or discrepancies between the default values of the plain and unitful versions.
Note that comparisons at 25 °C cannot detect errors in temperature parameters
because all temperature responses are normalized at 25 °C, so the tests below
always cover a range of leaf temperatures.
=#

using Test
import Ecophys
import Unitful
import Unitful: K, J, kJ, mol, mmol, μmol, m, s, W, Pa, kPa, °C, dimension, unit,
                ustrip, uconvert, Quantity
using Roots: A42
PH = Ecophys.Photosynthesis

# Units of the plain models (i.e., the units assumed by the non-unitful code)
const FLUX = μmol / m^2 / s
const COND = mol / m^2 / s
# Parameters with dimension of a flux that are expressed in mol/m^2/s (conductances)
const CONDUCTANCES = (:gso, :gbs, :kp25, :gm25)

# Strip units from a parameter of a unitful model, expressing it in the units
# assumed by the plain models
function to_plain(name::Symbol, x)
    x isa Quantity || return x
    d = dimension(x)
    u = d == dimension(J / mol) ? J / mol :
        d == dimension(J / K / mol) ? J / K / mol :
        d == dimension(μmol / mol) ? μmol / mol :
        d == dimension(Pa^-1) ? Pa^-1 :
        d == dimension(COND) ? (name in CONDUCTANCES ? COND : FLUX) :
        error("Unexpected dimension $(d) for parameter $(name)")
    ustrip(u, x)
end

# Build the plain model equivalent to a unitful model
plain_model(q::PH.C3Q) = PH.C3(; (f => to_plain(f, getfield(q, f)) for f in fieldnames(PH.C3Q))...)
plain_model(q::PH.C4Q) = PH.C4(; (f => to_plain(f, getfield(q, f)) for f in fieldnames(PH.C4Q))...)

# Express all unitful parameters in different (but equivalent) units
function alt_unit(x)
    x isa Quantity || return x
    d = dimension(x)
    u = d == dimension(J / mol) ? kJ / mol :
        d == dimension(J / K / mol) ? kJ / K / mol :
        d == dimension(μmol / mol) ? mmol / mol :
        d == dimension(Pa^-1) ? kPa^-1 :
        d == dimension(COND) ? mmol / m^2 / s :
        error("Unexpected dimension $(d)")
    uconvert(u, x)
end
alt_units(q::PH.C3Q) = PH.C3Q(; (f => alt_unit(getfield(q, f)) for f in fieldnames(PH.C3Q))...)
alt_units(q::PH.C4Q) = PH.C4Q(; (f => alt_unit(getfield(q, f)) for f in fieldnames(PH.C4Q))...)

# Run the plain and unitful versions of a model under the same conditions
function run_both(p, q, PAR, RH, Tleaf, Ca, O2, gb, net)
    rp = PH.photosynthesis(p, PAR = PAR, RH = RH, Tleaf = Tleaf, Ca = Ca, O2 = O2,
        gb = gb, net = net)
    rq = PH.photosynthesis(q, PAR = PAR * FLUX, RH = RH, Tleaf = Tleaf * K,
        Ca = Ca * μmol / mol, O2 = O2 * μmol / mol, gb = gb * COND, net = net)
    return rp, rq
end

# Unitful models with default and non-default parameter values
const C3Q_MODELS = [
    PH.C3Q(),
    PH.C3Q(simpleJ = true),
    PH.C3Q(Vcmax25 = 60.0FLUX, Jmax25 = 120.0FLUX, TPU25 = 8.0FLUX, gm25 = 0.2COND,
        Rd25 = 0.8FLUX, gso = 0.02COND, a1 = 0.9, b1 = 0.2e-3 / Pa)
]
const C4Q_MODELS = [
    PH.C4Q(),
    PH.C4Q(Vcmax25 = 50.0FLUX, Jmax25 = 180.0FLUX, kp25 = 0.3COND, gbs = 0.005COND,
        Rd25 = 2.0FLUX, gso = 0.02COND, a1 = 0.8, b1 = 0.1e-3 / Pa)
]

# Pairs of plain and unitful models to compare: the default constructors as
# shipped by the package (so that differences in default values are detected)
# plus plain models derived from each unitful model (so that non-default
# parameter values are also covered)
const MODEL_PAIRS = vcat([(PH.C3(), PH.C3Q()), (PH.C3(simpleJ = true), PH.C3Q(simpleJ = true)),
        (PH.C4(), PH.C4Q())],
    [(plain_model(q), q) for q in vcat(C3Q_MODELS, C4Q_MODELS)])

@testset "Units consistency of photosynthesis models" begin

    #############################################################################
    @testset "Default parameters of plain and unitful models agree" begin
        for (P, Q) in ((PH.C3(), PH.C3Q()), (PH.C4(), PH.C4Q()))
            @test fieldnames(typeof(P)) == fieldnames(typeof(Q))
            for f in fieldnames(typeof(P))
                @test getfield(P, f) ≈ to_plain(f, getfield(Q, f))
            end
        end
    end

    #############################################################################
    @testset "Default parameters have plausible magnitudes" begin
        for model in (PH.C3(), PH.C3Q(), PH.C4(), PH.C4Q())
            for f in fieldnames(typeof(model))
                name = string(f)
                v = to_plain(f, getfield(model, f))
                # Activation and deactivation energies are tens to hundreds of kJ/mol
                if startswith(name, "E_") || startswith(name, "D_")
                    @test 1e4 <= abs(v) <= 1e6
                    # Entropy terms are hundreds to thousands of J/mol/K
                elseif startswith(name, "S_")
                    @test 1e2 <= v <= 1e4
                end
            end
        end
    end

    #############################################################################
    @testset "Temperature responses are plausible" begin
        T15, T25, T35 = 288.15, 298.15, 308.15
        for model in (PH.C3(), PH.C4())
            # Arrhenius (no optimum): parameters increase with temperature with a
            # Q10 between 1.2 and 4 (Sc/o decreases with temperature)
            for (p25, E) in ((:Vcmax25, :E_Vcmax), (:Kmc25, :E_Kmc), (:Kmo25, :E_Kmo),
                (:Rd25, :E_Rd))
                k25 = getfield(model, p25)
                Ea = getfield(model, E)
                Q10_up = PH.arrhenius(k25, Ea, T35) / k25
                Q10_down = k25 / PH.arrhenius(k25, Ea, T15)
                @test 1.2 < Q10_up < 4.0
                @test 1.2 < Q10_down < 4.0
            end
            Sco = PH.arrhenius(model.Sco25, model.E_Sco, T35) / model.Sco25
            @test 0.5 < Sco < 0.9
            # Peaked response of Jmax with an optimum between 25 and 45 °C
            Jmax = [PH.peaked(model.Jmax25, model.E_Jmax, model.D_Jmax, model.S_Jmax, T)
                    for T in 273.15:1.0:333.15]
            Topt = (273.15:1.0:333.15)[argmax(Jmax)]
            @test 298.15 <= Topt <= 318.15
            @test PH.peaked(model.Jmax25, model.E_Jmax, model.D_Jmax, model.S_Jmax,
                T25) ≈ model.Jmax25
        end
        # Specific to C4
        c4 = PH.C4()
        @test 1.2 < PH.arrhenius(c4.kp25, c4.E_kp, T35) / c4.kp25 < 4.0
        # Specific to C3 (TPU and gm also have peaked responses)
        c3 = PH.C3()
        for (p25, E, D, S) in ((:TPU25, :E_TPU, :D_TPU, :S_TPU),
            (:gm25, :E_gm, :D_gm, :S_gm))
            vals = [PH.peaked(getfield(c3, p25), getfield(c3, E), getfield(c3, D),
                        getfield(c3, S), T) for T in 273.15:1.0:333.15]
            Topt = (273.15:1.0:333.15)[argmax(vals)]
            @test 298.15 <= Topt <= 318.15
        end
    end

    #############################################################################
    @testset "Plain and unitful models give the same results" begin
        Tleafs = 278.15:5.0:313.15 # 5 - 40 °C
        PARs = (0.0, 50.0, 200.0, 1000.0, 2000.0)
        Cas = (100.0, 400.0, 1000.0)
        RHs = (0.3, 0.8)
        gbs = (0.1, 1.0)
        O2 = 210e3
        for (p, q) in MODEL_PAIRS
            for Tleaf in Tleafs, PAR in PARs, Ca in Cas, RH in RHs, gb in gbs,
                net in (true, false)

                rp, rq = run_both(p, q, PAR, RH, Tleaf, Ca, O2, gb, net)
                @test unit(rq.A) == FLUX
                @test unit(rq.gs) == COND
                @test isapprox(ustrip(FLUX, rq.A), rp.A, rtol = 1e-10, atol = 1e-10)
                @test isapprox(ustrip(COND, rq.gs), rp.gs, rtol = 1e-10, atol = 1e-12)
            end
        end
    end

    #############################################################################
    @testset "Unitful models do not depend on the units of inputs or parameters" begin
        for q in vcat(C3Q_MODELS, C4Q_MODELS)
            qalt = alt_units(q)
            for Tc in (10.0, 25.0, 35.0), PAR in (100.0, 1500.0)
                ref = PH.photosynthesis(q, PAR = PAR * FLUX, Tleaf = (Tc + 273.15) * K,
                    RH = 0.7, Ca = 400.0μmol / mol, O2 = 210e3μmol / mol,
                    gb = 0.5COND)
                # Same parameters, inputs in different units (incl. Tleaf in °C)
                r1 = PH.photosynthesis(q, PAR = PAR * 1e-3mmol / m^2 / s,
                    Tleaf = Tc * °C, RH = 0.7, Ca = 0.4mmol / mol,
                    O2 = 210.0mmol / mol, gb = 500.0mmol / m^2 / s)
                # Parameters in different units, inputs in default units
                r2 = PH.photosynthesis(qalt, PAR = PAR * FLUX,
                    Tleaf = (Tc + 273.15) * K, RH = 0.7, Ca = 400.0μmol / mol,
                    O2 = 210e3μmol / mol, gb = 0.5COND)
                for r in (r1, r2)
                    # Outputs are always expressed in the documented units
                    @test unit(r.A) == FLUX
                    @test unit(r.gs) == COND
                    @test r.A ≈ ref.A rtol=1e-10
                    @test r.gs ≈ ref.gs rtol=1e-10
                end
            end
        end
    end

    #############################################################################
    @testset "Energy balance is consistent between plain and unitful models" begin
        opt = PH.SimpleOptical()
        for (q, gbm, gbmq) in ((PH.C3Q(), PH.simplegb(), PH.simplegbQ()),
            (PH.C4Q(), PH.simplegb(), PH.simplegbQ()),
            (PH.C4Q(), PH.gbAngle(), PH.gbAngleQ()))
            p = plain_model(q)
            for Tair in (283.15, 298.15, 308.15), PAR in (200.0, 800.0, 1500.0, 2000.0)
                NIR = 0.8 * PAR / 4.56 # W/m^2
                ws, RH, Ca, P, O2 = 1.0, 0.7, 400.0, 101325.0, 210e3
                # Residual of energy balance at a given leaf temperature
                Tleaf = Tair + 1.0
                res = PH.energybalance(Tleaf, gbm, p, opt, PAR, NIR, ws, RH, Tair,
                    Ca, P, O2)
                res_q = PH.energybalance(Tleaf * K, gbmq, q, opt, PAR * FLUX,
                    NIR * W / m^2, ws * m / s, RH, Tair * K, Ca * μmol / mol,
                    P * Pa, O2 * μmol / mol)
                @test ustrip(W / m^2, res_q) ≈ res rtol=1e-8
                # Same with temperatures in °C
                res_c = PH.energybalance((Tleaf - 273.15) * °C, gbmq, q, opt,
                    PAR * FLUX, NIR * W / m^2, ws * m / s, RH, (Tair - 273.15) * °C,
                    Ca * μmol / mol, P * Pa, O2 * μmol / mol)
                @test res_c ≈ res_q rtol=1e-8
                # Solution of the energy balance
                sol = PH.solve_energy_balance(p, gb = gbm, opt = opt, PAR = PAR,
                    NIR = NIR, ws = ws, RH = RH, Tair = Tair, Ca = Ca, P = P,
                    O2 = O2, xatol = 1e-8, order = A42())
                sol_q = PH.solve_energy_balance(q, gb = gbmq, opt = opt,
                    PAR = PAR * FLUX, NIR = NIR * W / m^2, ws = ws * m / s, RH = RH,
                    Tair = Tair * K, Ca = Ca * μmol / mol, P = P * 1e-3kPa,
                    O2 = O2 * 1e-3mmol / mol, xatol = 1e-8, order = A42())
                @test ustrip(K, sol_q.Tleaf) ≈ sol.Tleaf atol=1e-4
                @test ustrip(FLUX, sol_q.A) ≈ sol.A rtol=1e-4
                @test ustrip(COND, sol_q.Tr) ≈ sol.Tr rtol=1e-4
                # Outputs are always in the documented units (P was given in kPa)
                @test unit(sol_q.Tleaf) == K
                @test unit(sol_q.A) == FLUX
                @test unit(sol_q.Tr) == COND
                # Same with air temperature in °C (leaf temperature returned in K)
                sol_c = PH.solve_energy_balance(q, gb = gbmq, opt = opt,
                    PAR = PAR * FLUX, NIR = NIR * W / m^2, ws = ws * m / s, RH = RH,
                    Tair = (Tair - 273.15) * °C, Ca = Ca * μmol / mol, P = P * Pa,
                    O2 = O2 * μmol / mol, xatol = 1e-8, order = A42())
                @test unit(sol_c.Tleaf) == K
                @test sol_c.Tleaf ≈ sol_q.Tleaf atol=1e-4K
                @test sol_c.A ≈ sol_q.A rtol=1e-4
                @test sol_c.Tr ≈ sol_q.Tr rtol=1e-4
                # Transpiration with temperatures in °C
                Tr_c = PH.transpiration(gsw = 0.2COND, gbw = 1.0COND,
                    Tleaf = (Tleaf - 273.15) * °C, Tair = (Tair - 273.15) * °C,
                    P = P * Pa, RH = RH)
                Tr_k = PH.transpiration(gsw = 0.2COND, gbw = 1.0COND,
                    Tleaf = Tleaf * K, Tair = Tair * K, P = P * Pa, RH = RH)
                @test Tr_c ≈ Tr_k rtol=1e-10
                @test unit(Tr_c) == COND
                # Transpiration does not depend on the units of the inputs
                Tr_kpa = PH.transpiration(gsw = 200.0mmol / m^2 / s, gbw = 1.0COND,
                    Tleaf = Tleaf * K, Tair = Tair * K, P = P * 1e-3kPa, RH = RH)
                @test unit(Tr_kpa) == COND
                @test Tr_kpa ≈ Tr_k rtol=1e-10
            end
        end
    end
end
