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
  use constant_variables, only : pi,tolerance
  use power_parser_mod, only : QueryFuellist_variable, &
    QueryFuellist_array
  use fuel_variables, only : rhoMicro
  use meh_variables, only : nHours,plotLat,plotLong,unixTimeStart, &
    tempA,press,rHumid,sHumid,windF,sun_elevation,sun_azimuth,LAI, &
    sumShade,ghi,aod500,col_d_w,col_d_O3,cloud_frac,nzfuel
  implicit none
  
  ! Local Variables
  integer :: it,i,j,k,ift
  integer(int64) :: unixT
  real :: pw
  real :: tempS,moistS
  real :: QswIN,QlwIN
  real :: QswIN_dQdT,QlwIN_dQdT
  real :: QlwOUT,Qconv,Qevap
  real :: Jevap,av
  ! RK4 variables
  real :: k1,k2,k3,k4,moist_temp
  real :: dt_step
  ! Moisture history array for visualization
  real,allocatable :: moist_history(:,:,:,:,:)
  real,allocatable :: heat_history(:,:,:,:,:,:)
  real :: avg
  integer :: non_zero_count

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
  allocate(sumShade(nx,ny,nzfuel))
  allocate(sHumid(nhours))
  
  !---Allocate moisture history array (0:nHours to include initial state)
  allocate(moist_history(nfuel,nx,ny,nz,0:nHours))
  allocate(heat_history(5,nfuel,nx,ny,nz,0:nHours))
  
  !---Store initial moisture state (hour 0)
  moist_history(:,:,:,:,0) = moist(:,:,:,:)

  !---Calculate LAI
  ! TODO: Consider multiple fuel layers
  do k=1,nzfuel
    do j=1,ny
      do i=1,nx
        if(sum(rhof(:,i,j,k)).gt.tolerance)then
          LAI(i,j,k)=2*sum(rhof(:,i,j,k))/ &
            (pi*sum(rhoMicro*sizeScale(:,i,j,k)/nfuel))* &
            (zheight(i,j,k+1)-zheight(i,j,k))
        else
          LAI(i,j,k)=0.
        endif
      enddo
    enddo
  enddo
  non_zero_count = count(LAI > tolerance)
  avg = sum(LAI, mask = (LAI > tolerance)) / real(non_zero_count)
  print*,'Average, Min, and Max of LAI:', &
    avg,minval(LAI(:,:,2:nzfuel)),maxval(LAI(:,:,2:nzfuel))
  print*,'Min and Max of all fuel moisture:', &
    minval(moist(:,:,:,:)),maxval(moist(:,:,:,:))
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
    sumShade=0.
    call calcShade(sun_elevation,sun_azimuth,LAI,sumShade)

    ! Apply heating terms across entire domain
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
              ! Evolve moisture using RK4 (1 hour timestep)
              dt_step = 3600. ! seconds
              av=2.*rhof(ift,i,j,k)/rhoMicro/sizeScale(ift,i,j,k)
              
              ! Compute k1 (derivative at current state)
              call compute_tempS_from_moist(tempS,moistS,QswIN,QlwIN, &
                QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                tempA(it),moist(ift,i,j,k),sizescale(ift,i,j,k), &
                windF(it),QlwOUT,Qconv,Qevap)
              call extEvapJ(Jevap,press(it),sHumid(it),tempA(it), &
                tempS,moistS,sizescale(ift,i,j,k),windF(it))
              k1=-Jevap*av/rhof(ift,i,j,k)

              ! Compute k2 (derivative at midpoint using k1)
              moist_temp = max(0.,moist(ift,i,j,k)+0.5*k1*dt_step)
              call compute_tempS_from_moist(tempS,moistS,QswIN,QlwIN, &
                QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                tempA(it),moist_temp,sizescale(ift,i,j,k),windF(it), &
                QlwOUT,Qconv,Qevap)
              call extEvapJ(Jevap,press(it),sHumid(it),tempA(it), &
                tempS,moistS,sizescale(ift,i,j,k),windF(it))
              k2=-Jevap*av/rhof(ift,i,j,k)
              
              ! Compute k3 (derivative at midpoint using k2)
              moist_temp = max(0.,moist(ift,i,j,k)+0.5*k2*dt_step)
              call compute_tempS_from_moist(tempS,moistS,QswIN,QlwIN, &
                QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                tempA(it),moist_temp,sizescale(ift,i,j,k),windF(it), &
                QlwOUT,Qconv,Qevap)
              call extEvapJ(Jevap,press(it),sHumid(it),tempA(it), &
                tempS,moistS,sizescale(ift,i,j,k),windF(it))
              k3=-Jevap*av/rhof(ift,i,j,k)
              
              ! Compute k4 (derivative at end using k3)
              moist_temp = max(0.,moist(ift,i,j,k)+k3*dt_step)
              call compute_tempS_from_moist(tempS,moistS,QswIN,QlwIN, &
                QswIN_dQdT,QlwIN_dQdT,press(it),sHumid(it), &
                tempA(it),moist_temp,sizescale(ift,i,j,k),windF(it), &
                QlwOUT,Qconv,Qevap)
              call extEvapJ(Jevap,press(it),sHumid(it),tempA(it), &
                tempS,moistS,sizescale(ift,i,j,k),windF(it))
              k4=-Jevap*av/rhof(ift,i,j,k)
              
              ! Combine RK4 stages
              moist(ift,i,j,k)=max(0.,moist(ift,i,j,k) &
                + dt_step*(k1+2.*k2+2.*k3+k4)/6.)
              ! Store heat fluxes from final RK4 stage (k4) for diagnostics
              ! These represent the most up-to-date rates at the end of timestep
              heat_history(1,ift,i,j,k,it)=QswIN
              heat_history(2,ift,i,j,k,it)=QlwIN
              heat_history(3,ift,i,j,k,it)=QlwOUT
              heat_history(4,ift,i,j,k,it)=Qconv
              heat_history(5,ift,i,j,k,it)=Qevap
            else
              heat_history(:,ift,i,j,k,it)=0.
            endif
          enddo
        enddo
      enddo
    enddo
    print*,'After hour ',it,'Temp (K):',tempA(it),'Press (Pa):', &
      press(it),'Humidity:',rHumid(it),'Winds (m/s):',windF(it)
    print*,'Min and Max of Surface Fuel Moisture:', &
      minval(moist(:,:,:,1)),maxval(moist(:,:,:,1))
    print*,'Min and Max of all fuel moisture:', &
      minval(moist(:,:,:,:)),maxval(moist(:,:,:,:))
    
    !---Store moisture state at this hour
    moist_history(:,:,:,:,it) = moist(:,:,:,:)
  enddo
  
  !---Write moisture history to file for visualization
  print *,'Writing moisture history to file...'
  open(unit=99,file=TRIM(TRIM(workdir)//filesep)//'moisture_history.dat', &
    form='unformatted',status='replace',access='stream')
  ! Write the full moisture history array
  write(99) moist_history(:,:,:,1:nzfuel,:)
  close(99)
  print *,'Moisture history written to: ', &
    TRIM(TRIM(workdir)//filesep)//'moisture_history.dat'
  print *,'Array dimensions: nfuel=',nfuel,' nx=',nx,' ny=',ny, &
    ' nz=',nzfuel,' nHours=',nHours
  
  print *,'Writing heat history to file...'
  open(unit=99,file=TRIM(TRIM(workdir)//filesep)//'heat_history.dat', &
    form='unformatted',status='replace',access='stream')
  ! Write the full heat history array
  write(99) heat_history(:,:,:,:,1:nzfuel,:)
  close(99)
  print *,'Heat history written to: ', &
    TRIM(TRIM(workdir)//filesep)//'heat_history.dat'
  print *,'Array dimensions: nfuel=',nfuel,' nx=',nx,' ny=',ny, &
    ' nz=',nzfuel,' nHours=',nHours
  
  !---Deallocate moisture history array
  deallocate(moist_history)

end subroutine meh_main

!-----------------------------------------------------------------------
! Helper subroutine to compute surface temperature from moisture
! using Newton's method to solve the energy balance equation
!-----------------------------------------------------------------------
subroutine compute_tempS_from_moist(tempS,moistS,QswIN,QlwIN,QswIN_dQdT, &
    QlwIN_dQdT,press,humid,tempA,moist,sizeScale,wind,QlwOUT,Qconv,Qevap)
  use constant_variables, only : tolerance
  use constantmeh_variables, only : h_evap
  implicit none
  
  ! Arguments
  real,intent(inout) :: tempS       ! Surface temperature (K)
  real,intent(out) :: moistS        ! Surface moisture content
  real,intent(in) :: QswIN          ! Incoming shortwave radiation (W/m^2)
  real,intent(in) :: QlwIN          ! Incoming longwave radiation (W/m^2)
  real,intent(in) :: QswIN_dQdT     ! Derivative of QswIN w.r.t. T
  real,intent(in) :: QlwIN_dQdT     ! Derivative of QlwIN w.r.t. T
  real,intent(in) :: press          ! Atmospheric pressure (Pa)
  real,intent(in) :: humid          ! Specific humidity
  real,intent(in) :: tempA          ! Atmospheric temperature (K)
  real,intent(in) :: moist          ! Fuel moisture content
  real,intent(in) :: sizeScale      ! Fuel characteristic size (m)
  real,intent(in) :: wind           ! Wind speed (m/s)
  real,intent(out) :: QlwOUT        ! Outgoing longwave radiation (W/m^2)
  real,intent(out) :: Qconv         ! Convective heat flux (W/m^2)
  real,intent(out) :: Qevap         ! Evaporative heat flux (W/m^2)
  
  ! Local variables
  real :: Qtot,Qtot_dQdT
  real :: QlwOUT_dQdT,Qconv_dQdT,Qevap_dQdT
  real :: moistS_hi,moistS_lo,moistS_mid
  real :: JExtHi,JExtLo,JExtMid,JIntHi,JIntLo,JIntMid
  real :: Kint,F_hi,F_lo,F_mid
  real :: dJdT
  integer :: iter_bisect
  integer,parameter :: max_iter_bisect=100
  
  ! Initialize with atmospheric temperature
  tempS = tempA
  Qtot = 100.
  
  ! Newton's Method to solve for surface temperature
  do while(abs(Qtot).gt.1.)
    call outLWrad(QlwOUT,tempS)
    call outLWrad_dQdT(QlwOUT_dQdT,tempS)
    call outConv(Qconv,sizeScale,wind,tempA,tempS)
    call outConv_dQdT(Qconv_dQdT,sizeScale,wind)

    ! Solve for surface moisture levels using bisection method
    ! We need to find moistSurf where JExtEvap(moistSurf) = JIntEvap(moistSurf)
    
    ! Initial guess 1: upper bound is bulk moisture
    moistS_hi = moist
    call extEvapJ(JExtHi,press,humid,tempA,tempS,moistS_hi,sizeScale, &
      wind)
    call intEvapJ(JIntHi,Kint,sizeScale,moist,moistS_hi)
    F_hi = JIntHi - JExtHi
    
    ! Initial guess 2: estimate from linearization or use 0
    moistS_lo = max(0.,moistS_hi-JExtHi/Kint)
    call extEvapJ(JExtLo,press,humid,tempA,tempS,moistS_lo,sizeScale, &
      wind)
    call intEvapJ(JIntLo,Kint,sizeScale,moist,moistS_lo)
    F_lo = JIntLo - JExtLo
    
    ! Bisection method to find where JIntEvap = JExtEvap
    iter_bisect = 0
    F_mid = F_hi  ! Initialize F_mid with one of the initial values
    moistS_mid = moistS_hi
    JExtMid = JExtHi
    JIntMid = JIntHi
    
    ! Check if we need to bracket the root (F_lo and F_hi should have opposite signs)
    ! If they don't bracket, try to expand the search interval
    if (F_lo * F_hi .gt. 0.) then
      ! Both have same sign - try to find a bracket
      ! Try moistS_lo = 0 if not already
      if (moistS_lo .gt. 0.) then
        moistS_lo = 0.
        call extEvapJ(JExtLo,press,humid,tempA,tempS,moistS_lo, &
          sizeScale,wind)
        call intEvapJ(JIntLo,Kint,sizeScale,moist,moistS_lo)
        F_lo = JIntLo - JExtLo
      endif
    endif
    
    do while(abs(F_mid).gt.tolerance.and.iter_bisect.lt.max_iter_bisect)
      iter_bisect = iter_bisect + 1
      
      ! Bisection: take midpoint of interval
      moistS_mid = 0.5*(moistS_lo + moistS_hi)
      
      ! Ensure moistS_mid stays within physical bounds [0, moist]
      moistS_mid = max(0., min(moist, moistS_mid))
      
      ! Evaluate fluxes at midpoint
      call extEvapJ(JExtMid,press,humid,tempA,tempS,moistS_mid, &
        sizeScale,wind)
      call intEvapJ(JIntMid,Kint,sizeScale,moist,moistS_mid)
      F_mid = JIntMid - JExtMid
      
      ! Update interval: replace the endpoint with same sign as midpoint
      if (F_mid * F_lo .gt. 0.) then
        ! F_mid and F_lo have same sign, replace lo with mid
        moistS_lo = moistS_mid
        F_lo = F_mid
        JExtLo = JExtMid
        JIntLo = JIntMid
      else
        ! F_mid and F_hi have same sign (or F_mid=0), replace hi with mid
        moistS_hi = moistS_mid
        F_hi = F_mid
        JExtHi = JExtMid
        JIntHi = JIntMid
      endif
      
    enddo
    
    ! Use the converged value
    Qevap = JExtMid*h_evap
    call extEvapJ_dJdT(dJdT,press,humid,tempA,tempS,moistS_mid, &
      sizeScale,wind)
    Qevap_dQdT = dJdT*h_evap
    
    Qtot = QswIN+QlwIN-QlwOUT+Qconv-Qevap
    Qtot_dQdT = QswIN_dQdT+QlwIN_dQdT-QlwOUT_dQdT &
      +Qconv_dQdT-Qevap_dQdT
    tempS=tempS-Qtot/Qtot_dQdT
  enddo
  
  ! Return the converged surface moisture
  moistS = moistS_mid
  
end subroutine compute_tempS_from_moist
