!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! Module for moisture evolution via heating (MEH). Assumes the 
! moisture conditions set up by Trees thus far begin a starting point
! and this code will evolve in time hourly until the desired time.
!
! Author: Alexander Josephson (9/26)
! Last Modified: 9/28/2026 - Replaced explicit Euler with RK4 for moisture evolution
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! © 2022. Triad National Security, LLC. All rights reserved.  This
! program was produced under U.S. Government contract 89233218CNA000001
! for Los Alamos National Laboratory (LANL), which is operated by Triad
! National Security, LLC for the U.S.  Department of Energy/National
! Nuclear Security Administration. All rights in the program are
! reserved by Triad National Security, LLC, and the U.S. Department of
! Energy/National Nuclear Security Administration. The Government is
! granted for itself and others acting on its behalf a nonexclusive,
! paid-up, irrevocable worldwide license in this material to reproduce,
! prepare derivative works, distribute copies to the public, perform
! publicly and display publicly, and to permit others to do so.
!-----------------------------------------------------------------------
subroutine meh_main
  use iso_fortran_env, only : int64
  use io_variables, only : workdir,filesep
  use grid_variables, only : nx,ny,nz,zheight,nfuel,rhof,sizescale,moist
  use constant_variables, only : tolerance
  use power_parser_mod, only : QueryFuellist_variable, &
    QueryFuellist_array
  use fuel_variables, only : rhoMicro
  use meh_variables, only : nHours,plotLat,plotLong,unixTimeStart, &
    tempA,press,rHumid,sHumid,windF,sun_elevation,sun_azimuth,LAI, &
    sumShade,ghi,aod500,col_d_w,col_d_O3,cloud_frac,nzfuel
  use constantmeh_variables, only : h_evap
  implicit none
  
  ! Local Variables
  integer :: it,its,i,j,k,ift
  integer(int64) :: unixT
  real :: pw
  real :: Qtot,Qtot_dQdT,tempS
  real :: QswIN,QlwIN,QlwOUT,Qconv,Qevap
  real :: QswIN_dQdT,QlwIN_dQdT,QlwOUT_dQdT,Qconv_dQdT,Qevap_dQdT
  real :: av
  ! RK4 variables
  real :: k1,k2,k3,k4,moist_temp
  real :: dt_substep

  ! Executable Code
  print *,'====================================='
  print *,' Running MEH to evolve fuel moisture '
  print *,'====================================='
  
  !-----Read Inputs
  call SetWorkingDirectory(workdir,filesep)
  open(unit=48,file=TRIM(TRIM(workdir)//filesep)//'fuellist', &
    form= 'formatted',status= 'old')
  call QueryFuellist_variable('unixTime',unixTimeStart,48,1491483600)
  call QueryFuellist_variable('plotLat',plotLat,48,35.8800)
  call QueryFuellist_variable('plotLong',plotLong,48,-106.3031)
  call QueryFuellist_variable('nHours',nhours,48,1)
  allocate(tempA(nhours),press(nhours),rhumid(nhours),windF(nhours))
  call QueryFuellist_array('TempHours',tempA,nhours,48,300.)
  call QueryFuellist_array('PressHours',press,nhours,48,101325.)
  call QueryFuellist_array('HumidityHours',rHumid,nhours,48,0.5)
  call QueryFuellist_array('WindHours',windF,nhours,48,1.0)
  close(48)
 
  !-----Initialization
  nzfuel = 1
  do ift=1,nfuel
    do k=1,nz
      if (sum(rhof(ift,:,:,k)).gt.tolerance) nzfuel = max(nzfuel,k)
    enddo
  enddo
  allocate(LAI(nx,ny,nzfuel))
  allocate(sumShade(nx,ny,nzfuel)); sumShade=0.
  allocate(sHumid(nhours))

  !---Calculate LAI
  ! TODO: Consider multiple fuel layers
  do k=1,nzfuel
    do j=1,ny
      do i=1,nx
        LAI(i,j,k)=sum(rhof(:,i,j,k)/rhoMicro* &
          (zheight(i,j,k+1)-zheight(i,j,k))/sizeScale(:,i,j,k))
      enddo
    enddo
  enddo
  !---Calculate specific humidities
  do it=1,nhours
    pw=rHumid(it)*611.2*exp(17.67*(tempA(it)-273.15)/(tempA(it)-29.65)) ! water vapor pressure (Pa)
    sHumid(it)=pw/press(it)
  enddo

  !-----Main Loop
  do it=1,nhours
    print*,'Evolving fuel moisture for hour ',it
    unixT=unixTimeStart+(it-1)*3600
    call sun_position(plotLat,plotLong,unixT,sun_elevation,sun_azimuth)
    call compute_ghi(ghi,sun_elevation,aod500,col_d_w,col_d_O3, &
      cloud_frac)
    print*,'Calculating Shade'
    call calcShade(sun_elevation,sun_azimuth,LAI,sumShade)

    ! Apply heating terms across entire domain
    do its=1,12 ! 5 minute chunks
      print '(a,i0,a,i0)',' Solving for surface temperature with &
        &energy balance for minutes ',(its-1)*5,'-',its*5
      tempS=tempA(it)
      call inLWrad(QlwIN,sHumid(it),press(it),tempA(it))
      call inLWrad_dQdT(QlwIN_dQdT,sHumid(it),press(it),tempA(it))
      do k=1,nzfuel
        do j=1,ny
          do i=1,nx
            call inSWrad(QswiN,ghi,sumShade(i,j,k))
            call inSWrad_dQdT(QswiN_dQdT,ghi,sumShade(i,j,k))
            do ift=1,nfuel
              if(rhof(ift,i,j,k).gt.tolerance)then
                ! Evolve moisture using RK4 (5 minute timestep)
                dt_substep = 300. ! 5 minutes in seconds
                av=2.*rhof(ift,i,j,k)/rhoMicro/sizeScale(ift,i,j,k)
                
                ! Compute k1 (derivative at current state)
                call compute_tempS_from_moist(tempS,QswIN,QlwIN, &
                  QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                  tempA(it),moist(ift,i,j,k),rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                call outEvap(Qevap,press(it),sHumid(it),tempA(it), &
                  tempS,moist(ift,i,j,k),rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                k1=-Qevap/h_evap*av/rhof(ift,i,j,k)
                print*,'mevap',k1*dt_substep,moist(ift,i,j,k)
                stop

                ! Compute k2 (derivative at midpoint using k1)
                moist_temp = max(0.,moist(ift,i,j,k)+0.5*k1*dt_substep)
                call compute_tempS_from_moist(tempS,QswIN,QlwIN, &
                  QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                  tempA(it),moist_temp,rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                call outEvap(Qevap,press(it),sHumid(it),tempA(it), &
                  tempS,moist_temp,rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                k2=-Qevap/h_evap*av/rhof(ift,i,j,k)
                
                ! Compute k3 (derivative at midpoint using k2)
                moist_temp = max(0.,moist(ift,i,j,k)+0.5*k2*dt_substep)
                call compute_tempS_from_moist(tempS,QswIN,QlwIN, &
                  QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                  tempA(it),moist_temp,rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                call outEvap(Qevap,press(it),sHumid(it),tempA(it), &
                  tempS,moist_temp,rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                k3=-Qevap/h_evap*av/rhof(ift,i,j,k)
                
                ! Compute k4 (derivative at end using k3)
                moist_temp = max(0.,moist(ift,i,j,k)+k3*dt_substep)
                call compute_tempS_from_moist(tempS,QswIN,QlwIN, &
                  QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                  tempA(it),moist_temp,rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                call outEvap(Qevap,press(it),sHumid(it),tempA(it), &
                  tempS,moist_temp,rhof(ift,i,j,k), &
                  sizescale(ift,i,j,k),windF(it))
                k4=-Qevap/h_evap*av/rhof(ift,i,j,k)
                
                ! Combine RK4 stages
                moist(ift,i,j,k)=max(0.,moist(ift,i,j,k) &
                  + dt_substep*(k1+2.*k2+2.*k3+k4)/6.)
              endif
            enddo
          enddo
        enddo
      enddo
      print*,'After minute ',its*5,'Temp (K):',tempA(it), &
        'Press (Pa):',press(it),'Humidity:',rHumid(it),'Winds (m/s):', &
        windF(it)
      print*,'Min and Max of Surface Fuel Moisture:', &
        minval(moist(:,:,:,1)),maxval(moist(:,:,:,1))
      print*,'Min and Max of all fuel moisture:', &
        minval(moist(:,:,:,:)),maxval(moist(:,:,:,:))
    enddo
  enddo

end subroutine meh_main

!-----------------------------------------------------------------------
! Helper subroutine to compute surface temperature from moisture
! using Newton's method to solve the energy balance equation
!-----------------------------------------------------------------------
subroutine compute_tempS_from_moist(tempS,QswIN,QlwIN,QswIN_dQdT, &
    QlwIN_dQdT,press,humid,tempA,moist,rhof,sizeScale,wind)
  implicit none
  
  ! Arguments
  real,intent(inout) :: tempS       ! Surface temperature (K)
  real,intent(in) :: QswIN          ! Incoming shortwave radiation (W/m^2)
  real,intent(in) :: QlwIN          ! Incoming longwave radiation (W/m^2)
  real,intent(in) :: QswIN_dQdT     ! Derivative of QswIN w.r.t. T
  real,intent(in) :: QlwIN_dQdT     ! Derivative of QlwIN w.r.t. T
  real,intent(in) :: press          ! Atmospheric pressure (Pa)
  real,intent(in) :: humid          ! Specific humidity
  real,intent(in) :: tempA          ! Atmospheric temperature (K)
  real,intent(in) :: moist          ! Fuel moisture content
  real,intent(in) :: rhof           ! Fuel density (kg/m^3)
  real,intent(in) :: sizeScale      ! Fuel characteristic size (m)
  real,intent(in) :: wind           ! Wind speed (m/s)
  
  ! Local variables
  real :: Qtot,Qtot_dQdT
  real :: QlwOUT,Qconv,Qevap
  real :: QlwOUT_dQdT,Qconv_dQdT,Qevap_dQdT
  
  ! Initialize with atmospheric temperature
  tempS = tempA
  Qtot = 100.
  
  ! Newton's Method to solve for surface temperature
  do while(abs(Qtot).gt.1.)
    call outLWrad(QlwOUT,tempS)
    call outLWrad_dQdT(QlwOUT_dQdT,tempS)
    call outConv(Qconv,sizeScale,wind,tempA,tempS)
    call outConv_dQdT(Qconv_dQdT,sizeScale,wind,tempA,tempS)
    call outEvap(Qevap,press,humid,tempA,tempS,moist,rhof,sizeScale, &
      wind)
    call outEvap_dQdT(Qevap_dQdT,press,humid,tempA,tempS,moist,rhof, &
      sizeScale,wind)
    
    Qtot = QswIN+QlwIN-QlwOUT+Qconv-Qevap
    Qtot_dQdT = QswIN_dQdT+QlwIN_dQdT-QlwOUT_dQdT &
      +Qconv_dQdT-Qevap_dQdT
    tempS=tempS-Qtot/Qtot_dQdT
  enddo
  print*,'Out information','tempS',tempS
  print*,'QswIN',QswIN,'QlwIN',QlwIN,'QlwOUT',QlwOUT,'Qconv',Qconv,'Qevap',Qevap
  
end subroutine compute_tempS_from_moist
