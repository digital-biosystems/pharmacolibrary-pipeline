// Fixed-size TK_Retention classes, one per pool count, for the shared template FMUs.
//
// nPool sizes the arrays A[nPool], Tb[nPool] and the states q[nPool]. FMI 2.0 cannot resize an
// array at runtime, so one compiled FMU serves only one pool count; each class below fixes it
// (with defaults of the right length) and is compiled once by export.fmu --templates.
// Emitted toxin models still extend Pharmacolibrary.Pharmacokinetic.Models.TK_Retention; the
// payload writer picks TK_Retention_<nPool> from the model's nPool.
model TK_Retention_1 "TK_Retention with one retention pool"
  extends Pharmacolibrary.Pharmacokinetic.Models.TK_Retention(nPool = 1, A = {1.0}, Tb = {30*86400});
end TK_Retention_1;

model TK_Retention_2 "TK_Retention with two retention pools"
  extends Pharmacolibrary.Pharmacokinetic.Models.TK_Retention(nPool = 2, A = {0.5, 0.5}, Tb = {0.30*86400, 6.27*86400});
end TK_Retention_2;

model TK_Retention_3 "TK_Retention with three retention pools"
  extends Pharmacolibrary.Pharmacokinetic.Models.TK_Retention(nPool = 3, A = {0.4, 0.4, 0.2}, Tb = {1*86400, 30*86400, 365*86400});
end TK_Retention_3;
