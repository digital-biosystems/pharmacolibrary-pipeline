model testmodel
extends Modelica.Icons.Example;
  Real M(start = 0.000400);
  Real C(displayUnit = "mg/l");
  parameter Real Vd = 0.0175;
  parameter Real Cl_nom = 0.1/(1000*60);
  Real Cl_eff "effective clearance";
equation
  Cl_eff = Cl_nom;
  C = M/Vd;
  der(M) = -Cl_eff*C;
  annotation(
    experiment(StartTime = 0, StopTime = 86400, Tolerance = 1e-06, Interval = 173.146),
  Documentation(info = "<html><head></head><body><div><b>Pharmacogenomic (PGx) models</b>&nbsp;seeks to quantify how inherited genetic variation modulates both drug&nbsp;pharmacokinetics and pharmacodynamics.</div><div><br></div><div>Example equation mode of 1-compartment PK model of gentamicine modified by PGx influence on clearance rate. Clearance rate can be influenced by &nbsp;SLC22A2 genotype. Clearance is changed by PGx using ClearanceModifier instance.</div><div><br></div></body></html>"));
end testmodel;