!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! Module for moisture evolution via heating (MEH). Assumes the 
! moisture conditions set up by Trees thus far begin a starting point
! and this code will evolve in time hourly until the desired time.
!
! Author: Alexander Josephson (9/26)
! Last Modified: 9/26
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
    sumShade,ghi,aod500,col_d_w,col_d_O3,cloud_frac
  use constantmeh_variables, only : h_evap
  implicit none
  
  ! Local Variables
  integer :: it,i,j,k,ift
  integer(int64) :: unixT
  real :: pw
  real :: Qtot,Qtot_dQdT,tempS
  real :: QswIN,QlwIN,QlwOUT,Qconv,Qevap
  real :: QswIN_dQdT,QlwIN_dQdT,QlwOUT_dQdT,Qconv_dQdT,Qevap_dQdT
  real :: av,dwdt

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
  ! TODO: reduce nz layers to lreduced
  allocate(LAI(nx,ny,nz))
  allocate(sumShade(nx,ny,nz)); sumShade=0.
  allocate(sHumid(nhours))

  !---Calculate LAI
  ! TODO: Consider multiple fuel layers
  do k=1,nz
    do j=1,ny
      do i=1,nx
        LAI(i,j,k)=sum(rhof(:,i,j,k)/rhoMicro* &
          (zheight(i,j,k+1)-zheight(i,j,k))/sizeScale(:,i,j,k))
      enddo
    enddo
  enddo
  !---Calculate specific humidities
  do it=1,nhours
    pw=rHumid(it)*611.64*exp(17.62*(tempA(it)-273.15)/(tempA(it)-29.65)) ! water vapor pressure (Pa)
    sHumid(it)=0.62199*pw/(press(it)-0.378*pw)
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
    print*,'Solving for surface temperature with energy balance'
    tempS=tempA(it)
    call inLWrad(QlwIN,sHumid(it),press(it),tempA(it))
    call inLWrad_dQdT(QlwIN_dQdT,sHumid(it),press(it),tempA(it))
    do k=1,nz 
      do j=1,ny
        do i=1,nx
          call inSWrad(QswiN,ghi,sumShade(i,j,k))
          call inSWrad_dQdT(QswiN_dQdT,ghi,sumShade(i,j,k))
          do ift=1,nfuel
            if(rhof(ift,i,j,k).gt.tolerance)then
              Qtot=100.
              
              ! Newton's Method to solve for surface temperature
              do while(abs(Qtot).gt.1.)
                call outLWrad(QlwOUT,tempS)
                call outLWrad_dQdT(QlwOUT_dQdT,tempS)
                call outConv(Qconv,sizescale(ift,i,j,k),windF(it), &
                  tempA(it),tempS)
                call outConv_dQdT(Qconv_dQdT,sizescale(ift,i,j,k), &
                  windF(it),tempA(it),tempS)
                call outEvap(Qevap,press(it),sHumid(it),tempA(it), &
                  tempS,moist(ift,i,j,k)*100,sizescale(ift,i,j,k), &
                  windF(it))
                call outEvap_dQdT(Qevap_dQdT,press(it),sHumid(it), &
                  tempA(it),tempS,moist(ift,i,j,k)*100, &
                  sizescale(ift,i,j,k),windF(it))

                Qtot = QswIN+QlwIN-QlwOUT+Qconv-Qevap
                Qtot_dQdT = QswIN_dQdT+QlwIN_dQdT-QlwOUT_dQdT &
                  +Qconv_dQdT-Qevap_dQdT
                tempS=tempS-Qtot/Qtot_dQdT
              enddo

              ! Evolve moisture 1 hour
              call outEvap(Qevap,press(it),sHumid(it),tempA(it),tempS, &
                moist(ift,i,j,k),sizescale(ift,i,j,k),windF(it))
              
              av=2.*rhof(ift,i,j,k)/rhoMicro/sizeScale(ift,i,j,k)
              dwdt=-Qevap/h_evap*av
              moist(ift,i,j,k)=max(0.,moist(ift,i,j,k) &
                -dwdt*3600./rhof(ift,i,j,k))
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
  enddo

end subroutine meh_main
