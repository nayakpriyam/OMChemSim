package DynamicsChecks "Checks of the common base for dynamic units (Holdup, LiquidHoldup) with a small test tank"
  import data = OMChemSim.Files.ChemsepDatabase;
  import OMChemSim.Types;

  model MS "Stream with Raoult's law"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.RaoultsLaw;
  end MS;

  model MSPR "Stream with Peng-Robinson"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.PengRobinson;
  end MSPR;

  model Tank "Smallest unit with the common base: one inlet, one outlet, heat duty Q"
    extends OMChemSim.Files.Models.LiquidHoldup;
    parameter Real Q(unit = "W") = 0;
    OMChemSim.Files.Interfaces.matConn In(Nc = Nc);
    OMChemSim.Files.Interfaces.matConn Out(Nc = Nc);
  equation
    Out.P = In.P;
    Out.F = In.F - Macc;
    for i in 1:Nc loop
      Out.x_pc[1, i] * Out.F = In.x_pc[1, i] * In.F - Macc_c[i];
    end for;
    Out.H * Out.F = In.H * In.F + Q - Eacc;
    Thold = Out.T;
    Hhold = Out.H;
    xhold_c = Out.x_pc[1, :];
    xvaphold = Out.xvap;
    Fhold = Out.F;
  end Tank;

  partial model Base "Benzene and toluene through the tank; feed given by F, T and x1"
    parameter data.Benzene benz;
    parameter data.Toluene tol;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {benz, tol};
    replaceable model Stream = MS constrainedby OMChemSim.Streams.MaterialStream;
    Stream S1(Nc = Nc, C = C), S2(Nc = Nc, C = C, Tguess = 330);
    Tank B(Nc = Nc, C = C, OutletCoef = 0.005);
    Real F, T, x1;
    Real In_c[Nc](each start = 0, each fixed = true) "Component fed minus withdrawn";
    Real In_E(start = 0, fixed = true, nominal = 1e6) "Energy fed minus withdrawn";
    parameter Real M0_c[Nc](each fixed = false), E0(fixed = false);
  initial equation
    M0_c = B.M_c;
    E0 = B.E;
  equation
    connect(S1.Out, B.In);
    connect(B.Out, S2.In);
    S1.P = 101325;
    S1.T = T;
    S1.F_p[1] = F;
    S1.x_pc[1, :] = {x1, 1 - x1};
    for i in 1:Nc loop
      der(In_c[i]) = if B.Dynamics == Types.Dynamics.Dynamic then S1.F_pc[1, i] - S2.F_pc[1, i] else 0;
    end for;
    der(In_E) = if B.Dynamics == Types.Dynamics.Dynamic then S1.F_p[1] * S1.H_p[1] - S2.F_p[1] * S2.H_p[1] + B.Q else 0;
    when terminal() then
      assert(max(abs(B.M_c[i] - M0_c[i] - In_c[i]) for i in 1:Nc) < 1e-4 * max(1, B.M), "The material balance over the run does not close");
      assert(abs(B.E - E0 - In_E) < 1e-4 * max(1, abs(E0)), "The energy balance over the run does not close");
    end when;
  end Base;

  model SteadyDefault "Without any option the unit is steady: outlet = inlet"
    extends Base;
  equation
    F = 50; T = 330; x1 = 0.5;
    assert(abs(S2.T - 330) < 1e-6 and abs(S2.F_p[1] - 50) < 1e-9 and abs(B.M) < 1e-12, "Not the steady-state result");
  end SteadyDefault;

  model StaysSteady "Started from the steady state with a constant feed: nothing may change"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, Q = 1e5));
    parameter Real L0(fixed = false);
  initial equation
    L0 = B.Level;
  equation
    F = 50; T = 330; x1 = 0.5;
    assert(abs(B.Level - L0) < 1e-6 and abs(S2.F_p[1] - 50) < 1e-4, "The steady state drifts");
  end StaysSteady;

  model StepFeed "Started from the steady state; at 500 s a step in flow, temperature and composition"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic));
  equation
    F = if time < 500 then 50 else 55;
    T = if time < 500 then 330 else 340;
    x1 = if time < 500 then 0.5 else 0.6;
  end StepFeed;

  model StepFeedPR "The same step with Peng-Robinson"
    extends StepFeed(redeclare model Stream = MSPR);
  end StepFeedPR;

  model FillExact "Started from given values, contents = feed: the level against the exact solution of A dh/dt = Fv - K sqrt(h)"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, InitialState = Types.InitialState.GivenValues, Level_start = 0.25, T_start = 330, x_start = {0.5, 0.5}));
    Real s "sqrt of the level", a "sqrt of the final level", tExact "Time at which the exact solution reaches this level";
  equation
    F = 50; T = 330; x1 = 0.5;
    s = sqrt(B.Level);
    a = F * B.Vliq / B.M / B.OutletCoef;
    tExact = -2 * B.Volume / B.Height / B.OutletCoef * (s - 0.5 + a * log((a - s) / (a - 0.5)));
    assert(abs(tExact - time) < 0.05, "The level differs from the exact solution");
  end FillExact;

  model FixedLevel "Fixed level, started from given values"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, LevelSpec = Types.LevelSpec.FixedLevel, Level_spec = 1.2, InitialState = Types.InitialState.GivenValues, T_start = 310, x_start = {0.3, 0.7}));
  equation
    F = 50; T = 330; x1 = 0.5;
    assert(abs(B.Level - 1.2) < 1e-3, "The level is not constant");
  end FixedLevel;

  model FixedLevelSteadyStart "Fixed level, started from the steady state, with a ramp of the feed temperature"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, LevelSpec = Types.LevelSpec.FixedLevel));
  equation
    F = 50; x1 = 0.5;
    T = 330 + 10 * min(1, max(0, (time - 200) / 300));
  end FixedLevelSteadyStart;

  model LevelController "Outlet flow from an equation: PI control of the level"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, LevelSpec = Types.LevelSpec.Equation, InitialState = Types.InitialState.GivenValues, Level_start = 0.8, T_start = 330));
    Real I(start = 0, fixed = true);
  equation
    F = if time < 500 then 50 else 60; T = 330; x1 = 0.5;
    der(I) = (B.Level - 1) / 200;
    B.Fhold = 50 + 100 * (B.Level - 1 + I);
  end LevelController;

  model RunsEmpty "Feed of almost nothing: the tank empties without a numerical error"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, InitialState = Types.InitialState.GivenValues, Level_start = 0.5, T_start = 330));
  equation
    F = 1e-3; T = 330; x1 = 0.5;
  end RunsEmpty;

  model Overflows "Too large a feed: must stop with the message about the overflow"
    extends StepFeed(B(OutletCoef = 0.0035));
  end Overflows;
  partial model StreamCrossing "One stream whose temperature follows from its enthalpy H, which changes with time"
    parameter data.Benzene benz;
    parameter data.Toluene tol;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {benz, tol};
    replaceable model Stream = MS constrainedby OMChemSim.Streams.MaterialStream;
    Stream S1(Nc = Nc, C = C, Tguess = 350);
    Real H(unit = "kJ/kmol");
  equation
    S1.P = 101325;
    S1.F_p[1] = 50;
    S1.x_pc[1, :] = {0.5, 0.5};
    S1.H_p[1] = H;
  end StreamCrossing;

  model StreamBoils "Liquid to two phases to vapour"
    extends StreamCrossing;
  equation
    H = -28000 + 50 * time;
  end StreamBoils;

  model StreamBoilsPR "Liquid to two phases to vapour, with Peng-Robinson"
    extends StreamBoils(redeclare model Stream = MSPR);
  end StreamBoilsPR;

  model StreamCondenses "Vapour to two phases to liquid"
    extends StreamCrossing;
  equation
    H = 20000 - 48 * time;
  end StreamCondenses;

  model StreamCondensesPR "Vapour to two phases to liquid, with Peng-Robinson"
    extends StreamCondenses(redeclare model Stream = MSPR);
  end StreamCondensesPR;

  model TankBoils "Too much heat: must stop with the message that the contents boil"
    extends Base(B(Dynamics = Types.Dynamics.Dynamic, InitialState = Types.InitialState.GivenValues, T_start = 330, Q = 2e6));
  equation
    F = 50; T = 330; x1 = 0.5;
  end TankBoils;
end DynamicsChecks;
