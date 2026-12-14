!-----------------------------------------------------------------------
! Collection of heating terms used in the service-energy balance
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
! Incoming shortwave radiation
!-----------------------------------------------------------------------
subroutine inSWrad(QswIN,ghi,shade)
  use meh_variables, only : leaf_albedo
  implicit none

  ! Local Variables
  real,intent(out) :: QswIN   ! Incoming shortwave radiation (W/m^2)
  real,intent(in) :: ghi      ! Global horizontal irradiance (W/m^2) 
  real,intent(in) :: shade    ! Fraction of shading in relation to 'Deep Shade' 

  ! Executable Code
  QswIN=(1.-leaf_albedo)*ghi*(1.-min(shade,0.95))/2. 
  ! 5% of SW will always get through for ambient light 
  ! Divide by 2 as only half the surface area is assumed facing the sun
end subroutine inSWrad

!-----------------------------------------------------------------------

subroutine inSWrad_dQdT(QswIN_dQdT,ghi,shade)
  use meh_variables, only : leaf_albedo
  implicit none

  ! Local Variables
  real,intent(out) :: QswIN_dQdT  ! Derivative of incoming shortwave radiation with regard to surface temperature (W/m^2 K)
  real,intent(in) :: ghi          ! Global horizontal irradiance (W/m^2) 
  real,intent(in) :: shade        ! Fraction of shading in relation to 'Deep Shade' 

  ! Executable Code
  QswIN_dQdT=0.*(1.-leaf_albedo)*ghi*(1.-min(shade,0.95))/2. 
  ! 5% of SW will always get through for ambient light 
  ! Divide by 2 as only half the surface area is assumed facing the sun
end subroutine inSWrad_dQdT

!-----------------------------------------------------------------------
! Incoming longwave radiation
!-----------------------------------------------------------------------
subroutine inLWrad(QlwIN,humid,press,tempA)
  use meh_variables, only : sigma,cloud_frac
  implicit none

  ! Local Variables
  real,intent(out) :: QlwIN   ! Incoming longwave radiation (W/m^2)
  real,intent(in) :: humid    ! Specific humidity
  real,intent(in) :: press    ! Atmospheric pressure (Pa)
  real,intent(in) :: tempA    ! Atmopsheric temperature (K)

  real :: emis_sky,emis_clear,emis_ground,emis_av

  ! Executable Code
  emis_clear=1.24*(humid*press/100./tempA)**(1./7.) ! Brutsaert (1975) clear-sky emissivity
  emis_sky=(1-cloud_frac)*emis_clear+cloud_frac*1.
  emis_ground=0.96
  emis_av=(emis_sky+emis_ground)/2.
  
  QlwIN =emis_av*sigma*tempA**4.
end subroutine inLWrad

!-----------------------------------------------------------------------

subroutine inLWrad_dQdT(QlwIN_dQdT,humid,press,tempA)
  use meh_variables, only : sigma,cloud_frac
  implicit none

  ! Local Variables
  real,intent(out) :: QlwIN_dQdT  ! Derivative of incoming longwave radiation with respect to surface temperature (W/m^2 K)
  real,intent(in) :: humid        ! Specific humidity
  real,intent(in) :: press        ! Atmospheric pressure (Pa)
  real,intent(in) :: tempA        ! Atmopsheric temperature (K)

  real :: emis_sky,emis_clear,emis_ground,emis_av

  ! Executable Code
  emis_clear=1.24*(humid*press/100./tempA)**(1./7.) ! Brutsaert (1975) clear-sky emissivity
  emis_sky=(1-cloud_frac)*emis_clear+cloud_frac*1.
  emis_ground=0.96
  emis_av=(emis_sky+emis_ground)/2.
  
  QlwIN_dQdT =0.*emis_av*sigma*tempA**4.
end subroutine inLWrad_dQdT

!-----------------------------------------------------------------------
! Outgoing longwave radiation
!-----------------------------------------------------------------------
subroutine outLWrad(QlwOUT,tempS)
  use meh_variables, only : sigma,leaf_emis
  implicit none

  ! Local Variables
  real,intent(out) :: QlwOUT  ! Outgoing longwave radiation (W/m^2)
  real,intent(in) :: tempS    ! Fuel surface temperature (K)

  ! Executable Code
  QlwOUT=leaf_emis*sigma*tempS**4
end subroutine outLWrad

!-----------------------------------------------------------------------

subroutine outLWrad_dQdT(QlwOUT_dQdT,tempS)
  use meh_variables, only : sigma,leaf_emis
  implicit none

  ! Local Variables
  real,intent(out) :: QlwOUT_dQdT ! Derivative of outgoing longwave radiation with respect to surface temperature (W/m^2 K)
  real,intent(in) :: tempS        ! Fuel surface temperature (K)

  ! Executable Code
  QlwOUT_dQdT=4.*leaf_emis*sigma*tempS**3
end subroutine outLWrad_dQdT

!-----------------------------------------------------------------------
! Convective heat transfer
!-----------------------------------------------------------------------
subroutine outConv(Qconv,sizeScale,wind,tempA,tempS)
  use constant_variables, only : PI
  use meh_variables, only : kinViscAir,thermCondAir
  implicit none

  ! Local Variables
  real,intent(out) :: Qconv     ! Outgoing longwave radiation (W/m^2)
  real,intent(in) :: wind       ! Ambient winds amongst the fuels (m/s)
  real,intent(in) :: sizeScale  ! Fuel characteristic size (m)
  real,intent(in) :: tempA      ! Atmospheric temperature (K)
  real,intent(in) :: tempS      ! Fuel surface temperature (K)

  real :: re,c,m,h

  ! Executable Code
  re=2.*sizeScale*wind/kinViscAir
  if(re.lt.40.)then
    c=0.911
    m=0.385
  else
    c=0.683
    m=0.466
  endif
  h=c/PI*re**m*thermCondAir/(2.*sizeScale) ! Optical average over full range of rotation is 2/pi
  ! Convective heat transfer over a cross-flow cylinder
  Qconv=h*(tempA-tempS)
end subroutine outConv

!-----------------------------------------------------------------------

subroutine outConv_dQdT(Qconv_dQdT,sizeScale,wind)
  use constant_variables, only : PI
  use meh_variables, only : kinViscAir,thermCondAir
  implicit none

  ! Local Variables
  real,intent(out) :: Qconv_dQdT! Derivative of outgoing longwave radiation with respect to fuel temperature (W/m^2 K)
  real,intent(in) :: wind       ! Ambient winds amongst the fuels (m/s)
  real,intent(in) :: sizeScale  ! Fuel characteristic size (m)

  real :: re,c,m,h

  ! Executable Code
  re=2.*sizeScale*wind/kinViscAir
  if(re.lt.40.)then
    c=0.911
    m=0.385
  else
    c=0.683
    m=0.466
  endif
  h=c/PI*re**m*thermCondAir/(2.*sizeScale) ! Optical average over full range of rotation is 2/pi
  ! Convective heat transfer over a cross-flow cylinder
  Qconv_dQdT=-h
end subroutine outConv_dQdT

!-----------------------------------------------------------------------
! Evaporation heat of reaction
!-----------------------------------------------------------------------
subroutine extEvapJ(Jevap,press,humid,tempA,tempS,moistSurf,sizeScale, &
    wind)
  use constantMEH_variables, only : Rgas,mw_air,mw_water,kinViscAir, &
    waterDiffAir
  implicit none

  ! Local Variables
  real,intent(out) :: Jevap       ! External mass flux due to evaporation (kg/s m^2)
  real,intent(in) :: humid        ! Specific humidity
  real,intent(in) :: press        ! Atmospheric pressure (Pa)
  real,intent(in) :: tempA        ! Atmospheric temperature (K)
  real,intent(in) :: tempS        ! Fuel surface temperature (K)
  real,intent(in) :: moistSurf    ! Fuel moisture content at the fuel surface
  real,intent(in) :: sizeScale    ! Fuel characteristic size (m)
  real,intent(in) :: wind         ! Ambient winds amongst the fuels (m/s)

  real :: gasVapPress,satVapPress,surfVapPress
  real :: a
  real :: Re,kms,c,n
  real :: density,mw
  real,parameter :: Sc=0.6 ! Schmidt number for water in air

  ! Executable Code
  !-Evaporation based on vapor pressure gradients
  gasVapPress=press*humid
  ! Calculate vapor pressure at the surface of the fuels by 
  ! computing the humidity percent at which the fuel would be 
  ! equilibriated (Fosberg, Rothermel, and Andrews, 1981) and 
  ! multiplying that fraction by the saturated vapor pressure 
  ! at the fuel surface (Bolton 1980)
  satVapPress=611.2*exp(17.67*(tempS-273.15)/(tempS-29.65)) ! Saturated vapor pressure, Bolton, 1980
  
  ! Estimate initial water activity with bulk moisture
  call surface_water_activity(a,moistSurf,tempS)
  surfVapPress=a*satVapPress
  
  ! Calculate mass transfer coefficient (kms)
  Re=2.*sizeScale*wind/kinViscAir
  if(Re.lt.40)then
    c=0.911
    n=0.385
  else
    c=0.683
    n=0.466
  endif
  kms=waterDiffAir/(2.*sizeScale)*c*Re**n*Sc**(1./3.)

  ! Calculate atmospheric density (kg/m3)
  mw = mw_water*humid+mw_air*(1.-humid)
  density=mw*press/(Rgas*tempA)

  Jevap=0.622*density*kms*(surfVapPress-gasVapPress)/press

end subroutine extEvapJ

!-----------------------------------------------------------------------

subroutine intEvapJ(Jevap,Kint,sizeScale,moistBulk,moistSurf)
  use fuel_variables, only : rhoMicro
  use constant_variables, only : tolerance
  implicit none

  ! Local Variables
  real,intent(out) :: Jevap       ! Internal mass flux due to evaporation (kg/s m^2)
  real,intent(out) :: Kint        ! Internal mass flux driver due to evaporation (kg/s m^2)
  real,intent(in) :: sizeScale    ! Fuel characteristic size (m)
  real,intent(in) :: moistBulk    ! Bulk fuel moisture content
  real,intent(in) :: moistSurf    ! Fuel moisture content at surface

  real :: Deff,epsl,tau,chi
  real,parameter :: rhoCrit=1540. ! Cell-wall density (kg/m^3)
  real,parameter :: Dwat=2.299e-9 ! Water self-diffusivity (m^2/s)
  real,parameter :: m_s=1.7       ! Fitted maximum moisture content to fill pores

  ! Executable Code
  ! Approximate internal water diffusivity
  epsl=(1-rhoMicro/rhoCrit)* &
    max(tolerance,moistSurf)/m_s ! Liquid-filled porosity of the fuel
  tau =3.0 ! Tortuosity based on low-end measurements in radial flow
  chi =0.2 ! Connectivity factor, based on high-end measurmn

  Deff=Dwat*epsl/tau*chi

  Kint=rhoMicro*Deff/sizeScale
  Jevap=Kint*(moistBulk-moistSurf)

end subroutine intEvapJ

!-----------------------------------------------------------------------

subroutine extEvapJ_dJdT(Jevap_dJdT,press,humid,tempA,tempS,moistS, &
    sizeScale,wind)
  !---------------------------------------------------------------------
  ! Calculate the derivative of external evaporative mass flux with 
  ! respect to surface temperature (dJ/dT). This is used in 
  ! Newton-Raphson iteration for solving the surface energy balance.
  !
  ! Mathematical relationship:
  !   Jevap = 0.622*density*kms*(surfVapPress - gasVapPres)/press
  !   where surfVapPress = a(T,moistS)*satVapPres(T)
  !
  ! Taking the derivative with respect to tempS:
  !   dJevap/dT = 0.622*density*kms/press * d(surfVapPress)/dT
  !   where d(surfVapPress)/dT = da/dT*satVapPres + a*d(satVapPres)/dT
  !-------------------------------------------------------------------------
  use constantMEH_variables, only : Rgas,mw_air,mw_water,kinViscAir, &
    waterDiffAir
  implicit none

  !--- Input/Output Variables ---
  real,intent(out) :: Jevap_dJdT  ! Derivative of evaporative mass flux (kg/s/m^2/K)
  real,intent(in) :: humid        ! Specific humidity (dimensionless)
  real,intent(in) :: press        ! Atmospheric pressure (Pa)
  real,intent(in) :: tempA        ! Atmospheric temperature (K)
  real,intent(in) :: tempS        ! Fuel surface temperature (K)
  real,intent(in) :: moistS       ! Fuel surface moisture content (kg/kg)
  real,intent(in) :: sizeScale    ! Fuel characteristic size (m)
  real,intent(in) :: wind         ! Ambient wind speed (m/s)

  !--- Local Variables: Vapor Pressure ---
  real :: gasVapPres              ! Gas-phase vapor pressure (Pa)
  real :: satVapPres              ! Saturated vapor pressure at surface (Pa)
  real :: dsatVapPres_dT          ! d(satVapPres)/dT (Pa/K)
  real :: dsurfVapPress_dT         ! d(surfVapPres)/dT (Pa/K)
  
  !--- Local Variables: Water Activity ---
  real :: a                       ! Water activity coefficient (dimensionless)
  real :: da_dT                   ! d(activity)/dT (1/K)
  
  !--- Local Variables: Mass Transfer ---
  real :: Re                      ! Reynolds number
  real :: kms                     ! Mass transfer coefficient (m/s)
  real :: c,n                     ! Mass transfer correlation coefficients
  real :: density                 ! Atmospheric density (kg/m^3)
  real :: mw                      ! Molecular weight of moist air (kg/mol)
  
  !--- Physical Constants ---
  real,parameter :: Sc=0.6        ! Schmidt number for water vapor in air
  
  ! Executable Code
  !-----------------------------------------------------------------------
  ! STEP 1: Calculate gas and saturated vapor pressures
  !-----------------------------------------------------------------------
  gasVapPres = press*humid
  
  ! Saturated vapor pressure and its derivative (Bolton, 1980)
  satVapPres = 611.2*exp(17.67*(tempS-273.15)/(tempS-29.65))
  dsatVapPres_dT = satVapPres*17.67*243.5/((tempS-29.65)**2)
  
  !-----------------------------------------------------------------------
  ! STEP 2: Calculate water activity (a) and its derivative (da/dT)
  !-----------------------------------------------------------------------
  ! Use CAST sorption model (consistent with extEvapJ)
  call surface_water_activity(a, moistS, tempS)
  call surface_water_activity_dT(da_dT, moistS, tempS)
  
  !-----------------------------------------------------------------------
  ! STEP 3: Calculate derivative of surface vapor pressure
  !-----------------------------------------------------------------------
  ! surfVapPress = a*satVapPres
  dsurfVapPress_dT = da_dT*satVapPres + a*dsatVapPres_dT
  
  !-----------------------------------------------------------------------
  ! STEP 4: Calculate mass transfer coefficient (kms)
  !-----------------------------------------------------------------------
  Re = 2.*sizeScale*wind/kinViscAir
  if(Re.lt.40.)then
    c = 0.911
    n = 0.385
  else
    c = 0.683
    n = 0.466
  endif
  kms = waterDiffAir/(2.*sizeScale)*c*Re**n*Sc**(1./3.)

  !-----------------------------------------------------------------------
  ! STEP 5: Calculate atmospheric density
  !-----------------------------------------------------------------------
  ! Note: density depends on tempA (atmospheric temperature), not tempS
  mw = mw_water*humid+mw_air*(1.-humid)
  density = mw*press/(Rgas*tempA)
  
  !-----------------------------------------------------------------------
  ! STEP 6: Calculate derivative of evaporative mass flux
  !-----------------------------------------------------------------------
  Jevap_dJdT = 0.622*density*kms*dsurfVapPress_dT/press
  
end subroutine extEvapJ_dJdT

!-----------------------------------------------------------------------

subroutine surface_water_activity(aw, moisture, temp_k)
  implicit none
  ! Estimate equilibrium water activity using the CAST sorption model.
  !
  ! Inputs:
  !   moisture : surface fuel moisture [kg water / kg dry fuel]
  !   temp_k   : surface temperature [K]
  !
  ! Outputs:
  !   aw       : water activity, 0 <= aw <= 1

  ! Local Variables
  real, intent(out) :: aw
  real, intent(in)  :: moisture
  real, intent(in)  :: temp_k

  real, parameter :: r_kj = 8.314462618e-3
  real :: b(6), a_t, x, delta_g

  ! Published CAST coefficients for spruce.
  real, parameter :: beta_spruce(6) = [304.2,1661.0,3.520,0.3895, &
    2.886,0.2006]

  ! Executable Code
  b = beta_spruce ! At some other point there might be other published values

  a_t = b(1)*exp(-b(2)/temp_k) + b(3) ! Temperature-dependent CAST coefficient
  x = moisture*a_t + b(4)             ! CAST moisture term
  delta_g = exp(-b(5)*log(x)) - b(6)  ! Differential Gibbs energy of sorption [kJ/mol]

  ! Delta_g <= 0 corresponds to saturated/free-water conditions
  if (delta_g.le.0.) then
    aw = 1.
  else
    aw = exp(-delta_g/(r_kj*temp_k))
  end if
  aw = min(1.,max(0.,aw))
end subroutine surface_water_activity

!-----------------------------------------------------------------------

subroutine surface_water_activity_dT(daw_dT, moisture, temp_k)
  implicit none
  ! Calculate the derivative of water activity with respect to temperature.
  ! This uses the CAST sorption model derivative.
  !
  ! Inputs:
  !   moisture : surface fuel moisture [kg water / kg dry fuel]
  !   temp_k   : surface temperature [K]
  !
  ! Outputs:
  !   daw_dT   : derivative of water activity w.r.t. temperature [1/K]

  ! Local Variables
  real, intent(out) :: daw_dT
  real, intent(in)  :: moisture
  real, intent(in)  :: temp_k

  real, parameter :: r_kj = 8.314462618e-3
  real :: b(6), a_t, da_t_dT, x, dx_dT, delta_g, ddelta_g_dT
  real :: aw

  ! Published CAST coefficients for spruce.
  real, parameter :: beta_spruce(6) = [304.2,1661.0,3.520,0.3895, &
    2.886,0.2006]

  ! Executable Code
  b = beta_spruce

  ! Calculate a_t and its derivative
  a_t = b(1)*exp(-b(2)/temp_k) + b(3)
  da_t_dT = b(1)*exp(-b(2)/temp_k)*b(2)/(temp_k**2)
  
  ! Calculate x and its derivative
  x = moisture*a_t + b(4)
  dx_dT = moisture*da_t_dT
  
  ! Calculate delta_g and its derivative
  delta_g = exp(-b(5)*log(x)) - b(6)
  
  ! Delta_g <= 0 corresponds to saturated/free-water conditions
  if (delta_g.le.0.) then
    daw_dT = 0.
  else
    ! ddelta_g/dT = exp(-b(5)*log(x)) * (-b(5)) * (1/x) * dx/dT
    ddelta_g_dT = exp(-b(5)*log(x))*(-b(5))*(dx_dT/x)
    
    ! aw = exp(-delta_g/(r_kj*temp_k))
    ! daw/dT = aw * d/dT[-delta_g/(r_kj*temp_k)]
    ! d/dT[-delta_g/(r_kj*temp_k)] = -1/(r_kj*temp_k)*ddelta_g/dT + delta_g/(r_kj*temp_k^2)
    aw = exp(-delta_g/(r_kj*temp_k))
    daw_dT = aw*(-ddelta_g_dT/(r_kj*temp_k) + delta_g/(r_kj*temp_k**2))
    
    ! Apply clamping: if clamped to 0 or 1, derivative is 0
    if (aw.ge.1. .or. aw.le.0.) then
      daw_dT = 0.
    endif
  end if
  
end subroutine surface_water_activity_dT
