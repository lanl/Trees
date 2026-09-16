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
  use io_variables, only : workdir,filesep
  use grid_variables, only : nx,ny,nz,zheight,nfuel,rhof,sizescale,moist
  use constant_variables, only : tolerance
  use power_parser_mod, only : QueryFuellist_variable, &
    QueryFuellist_array
  use fuel_variables, only : rhoMicro
  use meh_variables
  implicit none
  
  ! Local Variables
  integer :: it,i,j,k,ift
  integer(int64) :: unixT
  real :: Qtot,tempS
  real :: QswIN,QlwIN,QlwOUT,Qconv,Qevap
  real :: QswIN_dQdT,QlwIN_dQdT,QlwOUT_dQdT,Qconv_dQdT,Qevap_dQdT

  ! Executable Code
  print *,'====================================='
  print *,' Running MEH to evolve fuel moisture '
  print *,'====================================='
  
  !-----Read Inputs
  call SetWorkingDirectory(workdir,filesep)
  open(unit=48,file=TRIM(TRIM(workdir)//filesep)//'fuellist', &
    form= 'formatted',status= 'old')
  call QueryFuellist_variable('unixTime',unixTimeStart,48,1491483600)
  call QueryFuellist_variable('plotLong',plotLong,48,35.8800)
  call QueryFuellist_variable('plotLat',plotLat,48,-106.3031)
  call QueryFuellist_variable('nHours',nhours,48,1)
  call QueryFuellist_array('TempHours',tempA,nhours,48,300.)
  call QueryFuellist_array('PressHours',press,nhours,48,101325.)
  call QueryFuellist_array('HumidityHours',humid,nhours,48,0.5)
  call QueryFuellist_array('WindHours',windF,nhours,48,1.0)
  close(48)
 
  !-----Initialization
  ! TODO: reduce nz layers to lreduced
  allocate(LAI(nx,ny,nz))
  allocate(sumShade(nx,ny,nz))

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

  !-----Main Loop
  do it=1,nhours
    unixT=unixTimeStart+(it-1)*3600
    call sun_position(plotLat,plotLong,unixT,sun_elevation,sun_azimuth)
    call compute_ghi(ghi,sun_elevation,aod500,col_d_w,col_d_O3, &
      cloud_frac)
    call calcShade(sun_elevation,sun_azimuth,sumShade)

    tempS=tempA(it)
    call inLWrad(QlwIN,humid(it),press(it),tempA(it))
    do k=1,nz 
      do j=1,ny
        do i=1,nx
          call inSWrad(QswiN,ghi,sumShade(i,j,k))
          do ift=1,nfuel
            Qtot=100.
            do while(abs(Qtot).gt.tolerance)
              call outLWrad(QlwOUT,tempS)
              call outConv(Qconv,sizescale(ift,i,j,k),windF(it), &
                tempA(it),tempS)
              call outEvap(Qevap,press(it),tempA(it),tempS, &
              moist(ift,i,j,k),sizescale(ift,i,j,k),windF(it))
!            !----Calculate Heating Profiles
!            !--Radiative Heat Terms
!            !-Incoming shortwave radiation
!            QswIN=(1.-leaf_albedo)*ghi* &
!              (1.-min(sumShade(i,j,k),0.95))/2. 
!            ! 5% of SW will always get through for ambient light 
!            ! Divide by 2 as only half the surface area is assumed 
!            ! facing the sun
!            
!            !-Incoming longwave radiation
!            emis_g=0.52+0.0065*sqrt(humid(it)*press(it)) 
!            ! Brunt equation for gas emissivity
!            QlwIN =emis_g**sigma*tempA(it)
!
!            !-Outgoing longwave radiation
!            QlwOUT=leaf_emis*sigma*tempS(ift,i,j,k)**4
!
!            !--Heat Transfer Terms
!            !-Convective heat transfer
!            re=sizescale(ift,i,j,k)*windF(it)/kinViscAir
!            if(re.lt.40._wp)then
!              c=0.911_wp
!              m=0.385_wp
!            else
!              c=0.683_wp
!              m=0.466_wp
!            endif
!            h=c/pi*re**m*thermCondAir/sizeScale(it,i,j,k) ! AJJ optical average over full range of rotation is 2/pi
!            ! Convective heat transfer over a cross-flow cylinder
!            Qconv=h*(tempA(it)-tempS(ift,i,j,k))
!
!            !--Reaction Terms
!            !-Evaporation based on vapor pressure gradients
!            gasVapPres=press(it)*humid(it)
!            ! Calculate vapor pressure at the surface of the fuels by 
!            ! computing the humidity percent at which the fuel would be 
!            ! equilibriated (Fosberg, Rothermel, and Andrews, 1981) and 
!            ! multiplying that fraction by the saturated vapor pressure 
!            ! at the fuel surface (Bolton 1980)
!            satVapPres=611.2*exp(17.67*(tempA(it,i,j,k)-273.15) &
!              /(tempS(it,i,j,k)-29.65)) ! Saturated vapor pressure, Bolton, 1980
!            humid_regime=gasVapPres/satVapPres
!            TempFah=(Temps(it,i,j,k)-273.15)*9./5.+32.
!            if(humid_regime.lt.0.1)then
!              RHeqv=(moist(ift,i,j,k)*100-0.03229)/ &
!                (0.281073-0.0005578*TempFah)/100
!            elseif(humid_regime.lt.0.5)then
!              RHeqv=(moist(ift,i,j,k)*100-2.22749+0.014784*TempFah)/ &
!                0.160107/100
!            else
!              RHa=0.005565
!              RHb=-0.00063*TempFah-0.483199
!              RHc=21.0606-fuelMC
!              RHeqv=(-RHb+sqrt(RHb**2-4.*RHa*RHc))/(2.*RHa)/100
!            if(RHeqv.gt.1.) &
!              RHeqv=(-RHb-sqrt(RHb**2-4.*RHa*RHc))/(2.*RHa)/100
!            endif
!            surfVapPres=satVapPres*max(0.,RHeqv)
!          
!            density=mwAir*press(it)/(Rgas*tempA(it))
!            airR=density*cp_air*le**(2./3.)/h
!            !fuelR =
!            evapR=1./airR!+fuelR) ! Evaporation resistance considers only air at this point
!            Qevap=0.622*av*density*evapR*h_evap* &
!              (surfVapPres-gasVapPres)/press(it)
            enddo
          enddo
        enddo
      enddo
    enddo

    !----Solve for Surface Temperatures
    

    !----Calculate Rate of Evaporation


    !----Apply rate across the hour

  enddo

end subroutine meh_main
