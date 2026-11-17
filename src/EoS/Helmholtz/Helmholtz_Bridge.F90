! GAMER C ABI; arrays are immutable caller-owned tables. No mutable module state.
subroutine gamer_helm(rho,temp,ye,sumy,table,temps,rhos,out) bind(C)
  use, intrinsic :: ieee_arithmetic
  use iso_c_binding
  implicit none
  real(c_double), value :: rho,temp,ye,sumy
  real(c_double), intent(in) :: table(541,201,27),temps(201,5),rhos(541,5)
  real(c_double), intent(out) :: out(6)
  real(c_double) :: p,g,e,s,pd,pt,st,ed,et,sd,ea,ez,pel,ne,eta,etat,cv,cp,a,z
  p=ieee_value(0.0d0,ieee_quiet_nan)
  e=p; s=p; g=p; pt=p; et=p
  a=1.0d0/sumy
  z=ye/sumy
  call eos_helm(p,temp,rho,g,e,s,a,z,pd,pt,st,ed,et,sd,ea,ez,pel,ne,eta,etat,cv,cp,table,temps,rhos)
  out=[p,e,s,g,pt,et]
end subroutine
