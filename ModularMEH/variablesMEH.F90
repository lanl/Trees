!-----------------------------------------------------------------------
! Variables for the evolution of moisture profiles
!-----------------------------------------------------------------------
module meh_variables
  use iso_fortran_env, only : int64
  implicit none

  ! Executable Code
  ! User input variables
  integer :: nHours             ! Number of hours to evolve the moisture profile  
  real :: plotLat   = 35.8800   ! Latitude of the plot (default is Los Alamos)                 
  real :: plotLong  = -106.3031 ! Longitude of the plot (default is Los Alamos)
  integer(int64) :: unixTimeStart= 1491483600 ! Unix time (default is 6 April 2017 at 7:00 AM in Los Alamos)
  real,allocatable :: tempA(:)  ! Hourly temperature (K)
  real,allocatable :: press(:)  ! Hourly pressure (Pa) 
  real,allocatable :: rHumid(:) ! Hourly relative humidity
  real,allocatable :: windF(:)  ! Hourly wind speed amongst the fuels (m/s)

  integer :: nzfuel
  real :: sun_elevation,sun_azimuth
  real :: ghi
  real,parameter :: kinViscAir=1.51e-5  ! Kinematic viscosity of ambient air (m^2/s)
  real,parameter :: thermCondAir=0.025  ! Thermal conductivity of ambient air (W/m K)
  real,parameter :: sigma       = 5.670374419e-8 ! Stefan-Boltzman constant (W/m^2 K^4)
  real,parameter :: aod500      = 0.1   ! Aerosol optical depth at 500-550 nm
  real,parameter :: col_d_w     = 0.015 ! Total depth of column wpipitable water [m]
  real,parameter :: col_d_O3    = 0.003 ! Total depth of column wpipitable ozone [m-atm]
  real,parameter :: cloud_frac  = 0.05  ! Total cloud cover fraction 
  real,parameter :: leaf_albedo = 0.20  ! Estimated albedo for vegetation
  real,parameter :: leaf_emis   = 0.97  ! Estimated emissivity for vegetation
  real,allocatable :: sHumid(:) ! Hourly specific humidity
  real,allocatable :: LAI(:,:,:)
  real,allocatable :: sumShade(:,:,:)

end module meh_variables

!-----------------------------------------------------------------------
! Constant variables and arrays
!-----------------------------------------------------------------------
module constantMEH_variables
  implicit none
      
  real,parameter :: Rgas = 8.31432      ! Ideal gas constant (J/mol K)
  real,parameter :: kinViscAir=1.51e-5  ! Kinematic viscosity of ambient air (m^2/s)
  real,parameter :: thermCondAir=0.025  ! Thermal conductivity of ambient air (W/m K)
  real,parameter :: waterDiffAir=2.5e-5 ! Diffusivity of water in air (m^2/s)
  real,parameter :: cp_air=1005.        ! Heat capacity of air (J/kg K)
  real,parameter :: cp_water=1996.      ! Heat capacity of water vapor (J/kg K)
  real,parameter :: mw_air=0.02897      ! Molecular weight of air (kg/mol)
  real,parameter :: mw_water=0.01802    ! Molecular weight of water vapor (kg/mol)
  real,parameter :: h_evap=2.45e6       ! Latent heat of evaporation (J/kg)

end module constantMEH_variables

