module ThermalPhysiologyLsqFitExt

using LsqFit: curve_fit
import ThermalPhysiology

ThermalPhysiology._curve_fit(args...) = curve_fit(args...)

end
