!-----------------------------------------------------------------------
! calcShade calculates the shading experienced in a given computational
! cell based off sun position and vegetation configuration.
!-----------------------------------------------------------------------
subroutine calcShade(sun_elevation,sun_azimuth,LAI,sumShade)
  use grid_variables, only : nx,ny,dx,dy,zheight
  use constant_variables, only : tolerance
  use meh_variables, only : nzfuel
  Implicit None

  ! Local Variables
  real,intent(in) :: sun_elevation,sun_azimuth
  real,intent(in) :: LAI(nx,ny,nzfuel)
  real,intent(out) :: sumShade(nx,ny,nzfuel)

  integer :: i,j,k
  integer :: i1,j1,k1
  real :: DeepShadeLAI=10.
  real :: dir(3)
  real :: z1top,z2top,z3top,z4top
  real :: xf,yf,zf
  real :: t,tx,ty,tz
  real :: ray_origin(3),top_plane(3,4)
  real,external :: zcart

  ! Executable Code
  ! ----- Section 2 Cast Shade on cells based on elevated fuels, sun
  ! ----- angle, and TODO:topography (considerations for night)
  
  ! Ray direction
  dir(1)=cos(sun_elevation)*sin(sun_azimuth)
  dir(2)=cos(sun_elevation)*cos(sun_azimuth)
  dir(3)=sin(sun_elevation)
  do k=1,nzfuel
    do j=1,ny
      do i=1,nx
        i1=i
        j1=j
        k1=k
        xf=dx*(i1-0.5)
        yf=dy*(j1-0.5)
        zf=(zheight(i1,j1,k1)+zheight(i1,j1,k1+1))/2.
        do while(i1.ge.1.and.i1.le.nx.and.j1.ge.1.and.j1.le.ny.and. &
          k1.ge.1.and.k1.le.nzfuel.and.sumShade(i,j,k).le.0.95)

          if(dir(1).gt.0)then
            tx=(i1*dx-xf)/dir(1)
          else
            tx=(i1*dx-dx-xf)/dir(1)
          endif
          if(dir(2).gt.0)then
            ty=(j1*dy-yf)/dir(2)
          else
            ty=(j1*dy-dy-yf)/dir(2)
          endif
          top_plane(:,1)=(/dx*i1,dy*j1-0.5*dy, &
            (zheight(i1,j1,k1+1)+zheight(min(i1+1,nx),j1,k1+1))/2./)
          top_plane(:,2)=(/dx*(i1-1),dy*j1-0.5*dy, &
            (zheight(i1,j1,k1+1)+zheight(max(i1-1,1),j1,k1+1))/2./)
          top_plane(:,3)=(/dx*i1-0.5*dx,dy*j1, &
            (zheight(i1,j1,k1+1)+zheight(i1,min(j1+1,ny),k1+1))/2./)
          top_plane(:,4)=(/dx*i1-0.5*dx,dy*(j1-1), &
            (zheight(i1,j1,k1+1)+zheight(i1,max(j1-1,1),k1+1))/2./)
          ray_origin=(/xf,yf,zf/)
          call plane_intrsect(top_plane,ray_origin,dir,tz)

          ! Intersection with cell face
          t=min(tx,ty,tz)
          sumShade(i,j,k)=sumShade(i,j,k) &
            +t/(zheight(i1,j1,k1+1)-zheight(i1,j1,k1)) &
            *LAI(i1,j1,k1)/DeepShadeLAI
          if(abs(t-tx).lt.tolerance)then
            i1=i1+int(sign(1.,dir(1)))
          elseif(abs(t-ty).lt.tolerance)then
            j1=j1+int(sign(1.,dir(2)))
          else
            k1=k1+1
          endif
         
          xf=xf+dir(1)*t
          yf=yf+dir(2)*t
          zf=zf+dir(3)*t
        enddo
      enddo
    enddo
  enddo
  
end subroutine calcShade

!-----------------------------------------------------------------------
! ray_plane_intersection calculates the intersection point and distance
! between a ray and a plane in 3D cartesian coordinates
!-----------------------------------------------------------------------
subroutine plane_intrsect(plane_points,ray_origin,ray_dir,distance)
  use constant_variables, only : tolerance
  implicit none

  ! Inputs
  real,intent(in) :: plane_points(3,4)
  real,intent(in) :: ray_origin(3)
  real,intent(in) :: ray_dir(3)

  ! Outputs
  real,intent(out) :: distance

  ! Local variables
  real :: u(3), v(3), normal(3)
  real :: numerator, denominator
  real :: normal_mag

  ! Executable Code
  ! Two vectors in the plane
  u = plane_points(:,2) - plane_points(:,1)
  v = plane_points(:,3) - plane_points(:,1)

  ! Plane normal: u cross v
  normal(1) = u(2)*v(3) - u(3)*v(2)
  normal(2) = u(3)*v(1) - u(1)*v(3)
  normal(3) = u(1)*v(2) - u(2)*v(1)

  normal_mag = sqrt(sum(normal**2))

  ! Degenerate plane or ray direction
  numerator = dot_product(normal,plane_points(:,1) - ray_origin)
  denominator = dot_product(normal, ray_dir)

  ! Ray is parallel to the plane
  if (abs(denominator) <= tolerance*normal_mag) then
    ! If numerator is also approximately zero, the origin lies
    ! in the plane and the minimum intersection distance is zero.
    if (abs(numerator) <= tolerance*normal_mag) then
      distance = 0.0
    end if
    return
  end if

  ! Ray parameter
  distance = numerator / denominator
  
  ! Intersection lies behind the point of origin (possible if slope of 
  ! plane is greater than slope of line) 
  if(distance.lt.0.) &
    distance=1./tolerance

end subroutine plane_intrsect

!-----------------------------------------------------------------------
! sun_position calculates the zenith and azimuth (in radians) of the sun
! based on the geodetic position and UTC time.
!-----------------------------------------------------------------------
subroutine sun_position(lat_deg,long_deg,unixT,elevation,azimuth)
  use constant_variables, only : pi
  use,intrinsic :: iso_fortran_env, only : int64
  implicit none

  ! Local Variables
  integer(int64),intent(in) :: unixT ! Unix Time (s)
  real,intent(in)  :: lat_deg     ! Geodetic latitude (+N, degrees)
  real,intent(in)  :: long_deg    ! Geodetic longitude (+E, degrees)
  real,intent(out) :: elevation   ! Solar elevation angle (radians)
  real,intent(out) :: azimuth     ! Solar azimuth from true north, increasing eastward (radians)

  real :: L0,M,C,lambda
  real :: yfac,EoT_min
  real :: Hr,Ha
  real :: phi,delta
  real,parameter :: e=0.016708634 ! Eccentricity of Earth's Orbit
  real,parameter :: eps=0.4091    ! Mean obliquity (mean)

  ! Executable Code
  ! ---- Sun apparent longitude & obliquity
  L0 = modulo(REAL(unixT)/5022440.-183.6045,2.*pi) ! Mean longitude (geom. not reduced, radians)
  M  = modulo(REAL(unixT)/5022680.-182.2505,2.*pi) ! Mean anomaly (radians)
  C  = 0.03342*sin(M)                  ! Equation of center (radians)
  lambda = L0+C                           ! True Longitude (radians)
  delta=asin(sin(eps)*sin(lambda))        ! Declination (radians)

  ! ---- Equation of time (minutes)
  yfac = tan(eps/2.)**2
  EoT_min = 720./pi*(yfac*sin(2.*L0)-2.*e*sin(M)+ &
    4.*e*yfac*sin(M)*cos(2.*L0)-yfac*yfac*sin(4.*L0)/2.-1.25*e*e*sin(2.*M))

  ! ---- Local true solar time and hour angle
  !   TST (min) = 60*UT + EoT + 4*lon
  Hr=MOD(REAL(MOD(unixT,86400_int64))/60.+ &
    EoT_min+4.*long_deg,1440.)
  ! Handle wrapping: if Hr is negative after mod, add 1440
  if(Hr.lt.0.) Hr=Hr+1440.
  ! Hour angle: 0 at solar noon (720 min), negative before noon, positive after
  Ha=pi*(Hr/720.-1.)

  ! ---- Topocentric altitude and azimuth
  phi = lat_deg*pi/180.
  elevation = asin(sin(phi)*sin(delta)+cos(phi)*cos(delta)*cos(Ha))
  ! Azimuth from North, increasing eastward (0 to 2*pi)
  ! Using standard solar position formula
  azimuth = atan2(-sin(Ha)*cos(delta), &
                  cos(phi)*sin(delta)-sin(phi)*cos(delta)*cos(Ha))
  if(azimuth.lt.0.) azimuth=azimuth+2.*pi

end subroutine sun_position

!-----------------------------------------------------------------------
! compute_ghi estimates the global horizontal irradiance (shortwave
! radiation flux [W/m^2]) at a given time and place.
! Notes:
!   - Clear-sky baseline: Haurwitz GHI_cs ≈ 1098*cosZ*exp(-0.059/cosZ).
!   - AOD/PW/O3 tweaks are simple Beer-type broadband factors (calibratable).
!   - Clouds via Kasten–Czeplak CMF = 1 - 0.75*C^3.
!-----------------------------------------------------------------------
subroutine compute_ghi(ghi,sea,aod500,pw,oz,cloud_frac)
  use constant_variables, only : pi
  implicit none

  ! Local Variables
  real,intent(in) :: sea        ! solar elevation angle [radians; 0 = sun at horizon]
  real,intent(in) :: aod500     ! Aerosol optical depth at 500-550 nm (>=0)
  real,intent(in) :: pw         ! Precipitable water [m]
  real,intent(in) :: oz         ! Total column ozone [m-atm ~ 0.3 cm = 300 DU]
  real,intent(in) :: cloud_frac ! Total cloud fraction [0-1]  
  real,intent(inout) :: ghi     ! GHI on a horizontal plane [W/m^2]
    
  real :: ghi_cs, m_air
  real :: t_aero, t_water, t_ozone, t_cloud
  
  ! Executable Code
  ! ---- Clear-sky baseline (Haurwitz) ----
  ghi_cs=1098.*sin(sea)*exp(-0.059/sin(sea))

  ! ---- Airmass (Kasten–Young 1989) from zenith only ----
  ! Convert sza from radians to degrees for the formula
  m_air =1./(sin(sea)+0.50572*((6.07995+sea*180./pi)**(-1.6364)))

  ! ---- Broadband optical tweaks (very compact, tunable) ----
  t_aero  =exp(-aod500*m_air)           ! Treat AOD500 as effective broadband tau
  t_water =exp(-0.2986*(pw*m_air)**0.3) ! Empirical water vapor attenuation (kept modest)
  t_ozone =exp(-4.*oz*m_air)            ! Ozone absorption with effective k ≈ 0.04 cm^-1
  t_cloud =1.-0.75*cloud_frac**3        ! Clouds: Kasten-Czeplak CMF
  
  ghi=ghi_cs*t_aero*t_water*t_ozone*t_cloud

end subroutine compute_ghi
