!wdt update f_walltime to double precision
!...Temporarily called arps_be1 for testing...EMK 28 February 2001
!
!MODULE arps_be_module
!
!  IMPLICIT NONE
!  SAVE
!
!  REAL, PARAMETER :: mldepth_mb = 100.0
!
!END MODULE arps_be_module
!
!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE ARPS_BE1                 #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE ARPS_BE1(nx,ny,nz,                                           &
                    pres,hgt,tk,wmr,pclmethod,cptp,cape)  !             &
!                   lcl,lfc,el,li,cape,mcape,cin,tcap,cptp,             &
!                   pclpres,pclhgt)

!-----------------------------------------------------------------------
!     
! PURPOSE:
!
! Calculate the lifting condensation level (lcl), level of free
! convection (lfc), equilibrium level (el), lifted index (LI), 
! Convective Available Potential Energy (CAPE), Moist Convective 
! Potential Energy (MCAPE, includes water loading), convective 
! inhibition (CIN) and lid strength (tcap)  over the ARPS grid.
!
!-----------------------------------------------------------------------
!
! AUTHOR: Keith Brewster
! April, 1995   Based on OLAPS, hence LAPS, version of same.
!
! MODIFICATION HISTORY:
! 3/11/1996  (Keith Brewster)
! Cleaned-up, removed OLAPS artifacts.
!
! 26 February 2001 Eric Kemp
! Added code to allow for use of "surface based", "mean layer"
! (average potential temperature and moisture of lowest 100 mb),
! and "most unstable" parcel (defined as parcel with highest wet bulb
! potential temperature in lowest 300 mb AGL). Also added parcel
! height and parcel pressure arguments. 
!
! 24 May 2001 Eric Kemp
! Changed parcel height from MSL to AGL.
!
! 27 June 2001, Eric Kemp
! Modified code to pass 3-D arrays to most subroutines.  Removed scratch 
! array arguments in favor of automatic arrays.  Declared INTENT of
! arguments.  Updated documentation and format of code to match ARPS
! Fortran 90 standards.
! 
! 29 June 2001, Eric Kemp
! Removed variable twdf.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!    
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz     ! Dimensions of grid

  REAL, INTENT(IN) :: pres(nx,ny,nz)  ! Pressure (Pa)
  REAL, INTENT(IN) :: hgt(nx,ny,nz)   ! Height (km)
  REAL, INTENT(IN) :: tk(nx,ny,nz)    ! Temperature (K)
  REAL, INTENT(IN) :: wmr(nx,ny,nz)   ! Water vapor mixing ratio (kg/kg)
  INTEGER, INTENT(IN) :: pclmethod    ! 1 = surface based, 
                                      ! 2 = mean-layer, 
                                      ! 3 = most-unstable

!-----------------------------------------------------------------------
!
! Declare output arguments
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: cptp(nx,ny)     ! CPTP
  REAL, INTENT(OUT) :: cape(nx,ny)     ! Convective available potential 

  REAL :: lcl(nx,ny)      ! Lifted condensation level height 
  REAL :: lfc(nx,ny)      ! Level of free convection height 
  REAL :: el(nx,ny)       ! Equilibrium level height (m)
  REAL :: li(nx,ny)       ! Lifted index (Celsius)
  REAL :: mcape(nx,ny)    ! Moist convective available 
  REAL :: cin(nx,ny)      ! Convective inhibition (J/kg)
  REAL :: tcap(nx,ny)     ! Lid strength (K)
  REAL :: pclpres(nx,ny)  ! Pressure (mb) of MUCAPE parcel 
  REAL :: pclhgt(nx,ny)   ! Height (m AGL) of MUCAPE parcel 

!-----------------------------------------------------------------------
!
! Scratch space for calculations
!
!-----------------------------------------------------------------------

  REAL :: p3d(nx,ny,nz)      ! Pressure (mb)
  REAL :: ht3d(nx,ny,nz)     ! Height (m)
  REAL :: t3d(nx,ny,nz)      ! Temperature (C)
  REAL :: tv3d(nx,ny,nz)     ! Virtual temperature (K)
  REAL :: td3d(nx,ny,nz)     ! Dew point (C)
  REAL :: wmr3d(nx,ny,nz)    ! Water vapor mixing ratio (g/kg)
  REAL :: partem3d(nx,ny,nz) ! Parcel temperature (C)
  REAL :: buoy3d(nx,ny,nz)   ! Dry buoyancy (Dimensionless)
  REAL :: wload3d(nx,ny,nz)  ! Water loading (Dimensionless)
  REAL :: mbuoy3d(nx,ny,nz)  ! Moist buoyancy (Dimensionless)
  REAL :: pbesnd3d(nx,ny,nz) ! Dry potential buoyant energy (J/kg)
  REAL :: mbesnd3d(nx,ny,nz) ! Moist potential buoyant energy (J/kg)

  REAL :: tem1(nx,ny,nz)

!-----------------------------------------------------------------------
!
! Declare external functions
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: wmr2td1,tctotv1

!-----------------------------------------------------------------------
!
! Misc internal variables
!
!-----------------------------------------------------------------------

  INTEGER ::i,j,k,n,imid,jmid,nlevel

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  imid=(nx/2) + 1
  jmid=(ny/2) + 1   

!-----------------------------------------------------------------------
!
! Loop over all columns  
!
!-----------------------------------------------------------------------

  DO k = 1,nz
    DO j = 1,ny
      DO i = 1, nx
        n = k
        p3d(i,j,n) =  pres(i,j,k)
        ht3d(i,j,n) = hgt(i,j,k)
        wmr3d(i,j,n)= wmr(i,j,k) * 1000.
        t3d(i,j,n)  = tk(i,j,k) - 273.15
        td3d(i,j,n) = wmr2td1(p3d(i,j,n),wmr3d(i,j,n))
        tv3d(i,j,n) = tctotv1(t3d(i,j,n),wmr3d(i,j,n))
      END DO ! DO i = 2, nx-2
    END DO ! DO j = 2,ny-2
  END DO ! DO k = 2,nz-2

  nlevel = nz

  IF (pclmethod == 1) THEN ! Use sfc-based parcel.

    CALL sindex1(nx,ny,nz,nlevel,p3d,ht3d,t3d,tv3d,td3d,wmr3d,          &
                 partem3d,buoy3d,wload3d,mbuoy3d,pbesnd3d,mbesnd3d,     &
                 lcl,lfc,el,                                            &
                 li,cape,mcape,                                         &
                 cin,tcap,cptp)

     pclpres(:,:) = p3d(:,:,1)
     pclhgt(:,:) = 0.0 ! AGL

  ELSE IF (pclmethod == 2) THEN ! Use mean-layer parcel

    CALL mlindex(nx,ny,nz,nlevel,p3d,ht3d,t3d,tv3d,td3d,wmr3d,          &
                 partem3d,buoy3d,wload3d,mbuoy3d,pbesnd3d,mbesnd3d,     &
                 lcl,lfc,el,                                            &
                 li,cape,mcape,                                         &
                 cin,tcap,cptp,pclpres,pclhgt)

  ELSE IF (pclmethod == 3) THEN ! Use most-unstable parcel

    CALL muindex(nx,ny,nz,nlevel,p3d,ht3d,t3d,tv3d,td3d,wmr3d,          &
                 partem3d,buoy3d,wload3d,mbuoy3d,pbesnd3d,mbesnd3d,     &
                 lcl,lfc,el,                                            &
                 li,cape,mcape,                                         &
                 cin,tcap,cptp,pclpres,pclhgt)
  ELSE ! Invalid selection
    WRITE(6,*)'arps_be:  ERROR: Invalid selection of ',                 &
              'parcel method.  pclmethod = ',pclmethod
    WRITE(6,*)'Stopping program...'
    STOP       
  END IF

! i = imid
! j = jmid
! WRITE (6,*)                                                           &
!        ' n    p         t      tpar      buoy      wmr       be'
! DO n = 1,nlevel
!   WRITE(6,801) n,p3d(i,j,n),t3d(i,j,n),partem3d(i,j,n),               &
!                buoy3d(i,j,n),wmr3d(i,j,n),pbesnd3d(i,j,n)
!   801 FORMAT(1x,i2,f8.1,f10.2,f10.2,f10.4,f10.4,f10.1)
! END DO ! DO n = 1,nlevel
! WRITE(6,*)'lcl: ',lcl(i,j), 'cape: ',cape(i,j), 'CPTP: ',cptp(i,j)

  RETURN
END SUBROUTINE arps_be1


!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE MUINDEX                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE MUINDEX(nx,ny,nz,nlevel,p,ht,t,tv,td,w,                      &
                   partem,buoy,wload,mbuoy,pbesnd,mbesnd,               &
                   lcl_pbe,lfc,el,li,cape,mcape,cin,tcap,cptp,        &
                   pclpres,pclhgt)

!-----------------------------------------------------------------------
!
! PURPOSE:
!     
! Calculate Convective Available Potential Energy (CAPE)
! and related indices using the parcel with the greatest
! wet bulb potential temperature between the surface and 300 mb
! AGL.
!
!-----------------------------------------------------------------------
!
! AUTHOR:
!
! Eric Kemp, 23 February 2001
! Based on subroutine sindex and correspondence with John Hart of
! the Storm Prediction Center.
!
! MODIFICATION HISTORY:
!
! 24 May 2001, Eric Kemp
! Changed parcel height from MSL to AGL.
!
! 27 June 2001, Eric Kemp
! Modified code to use 3-D arrays instead of 1-D (columns).  Declared
! INTENT of arguments.  Fixed bug:  variables 'maxthetaw' and 
! 'tmpmaxthetaw' are now declared as REAL instead of INTEGER.  Updated 
! documentation and format of code to match ARPS Fortran 90 standards.
! NOTE:  k = 1 is considered to be the surface level, *not* k = 2.
! Commented out call to thwxn1.
!
! 29 June 2001, Eric Kemp
! Removed variable twdf.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz  ! Dimensions of grid
  INTEGER, INTENT(IN) :: nlevel    ! Max k-level to use for calculations

  REAL, INTENT(IN) :: p(nx,ny,nz)      ! Pressure (mb)
  REAL, INTENT(IN) :: ht(nx,ny,nz)     ! Height (m)
  REAL, INTENT(IN) :: t(nx,ny,nz)      ! Temperature (C)
  REAL, INTENT(IN) :: tv(nx,ny,nz)     ! Virtual temperature (K)
  REAL, INTENT(IN) :: td(nx,ny,nz)     ! Dew point (C)
  REAL, INTENT(IN) :: w(nx,ny,nz)      ! Water vapor mixing ratio (g/kg)
  REAL, INTENT(IN) :: partem(nx,ny,nz) ! Parcel temperature (C)
  REAL, INTENT(IN) :: buoy(nx,ny,nz)   ! Dry buoyancy (Dimensionless)
  REAL, INTENT(IN) :: wload(nx,ny,nz)  ! Water loading (Dimensionless)
  REAL, INTENT(IN) :: mbuoy(nx,ny,nz)  ! Moist buoyancy (Dimensionless)
  REAL, INTENT(IN) :: pbesnd(nx,ny,nz) ! Dry potential buoyant energy 
                                       ! (J/kg)
  REAL, INTENT(IN) :: mbesnd(nx,ny,nz) ! Moist potential buoyant energy 
                                       ! (J/kg)

!-----------------------------------------------------------------------
!
! Declare output arguments
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: lcl_pbe(nx,ny) ! Lifted condensation level height 
                                      ! (m)
  REAL, INTENT(OUT) :: lfc(nx,ny)     ! Level of free convection height 
                                      ! (m)
  REAL, INTENT(OUT) :: el(nx,ny)      ! Equilibrium level height (m)
  REAL, INTENT(OUT) :: li(nx,ny)      ! Lifted index (Celsius)
  REAL, INTENT(OUT) :: cape(nx,ny)    ! Convective available potential 
                                      ! energy (J/kg)
  REAL, INTENT(OUT) :: mcape(nx,ny)   ! Moist convective available 
                                      ! potential energy (J/kg)
  REAL, INTENT(OUT) :: cin(nx,ny)     ! Convective inhibition (J/kg)
  REAL, INTENT(OUT) :: tcap(nx,ny)    ! Lid strength (K)
  REAL, INTENT(OUT) :: cptp(nx,ny)    ! CPTP
  REAL, INTENT(OUT) :: pclpres(nx,ny) ! Pressure (mb) of MUCAPE parcel
  REAL, INTENT(OUT) :: pclhgt(nx,ny)  ! Height (m AGL) of MUCAPE parcel

!-----------------------------------------------------------------------
!
! Internal variables
!
!-----------------------------------------------------------------------

  REAL :: mcin(nx,ny)     ! Moist convective inhibition (J/kg)
  REAL :: plcl_pbe(nx,ny) ! Lifted condensation level pressure (mb)
  REAL :: tlcl_pbe(nx,ny) ! Lifted condensation level temperature (C)
  REAL :: thepcl(nx,ny)   ! Equivalent potential temperature of parcel
                          ! (C).
  REAL :: velneg(nx,ny)   ! Velocity from negative dry buoyancy (m/s)
  REAL :: mvelneg(nx,ny)  ! Velocity from negative moist buoyancy (m/s)

  REAL :: maxthetaw,tmpmaxthetaw

  INTEGER :: i,j,k

  REAL :: mup(nx,ny)      ! Most-unstable parcel pressure (mb)
  REAL :: muht(nx,ny)     ! Most-unstable parcel height (m)
  REAL :: mut(nx,ny)      ! Most-unstable parcel temperature (C)
  REAL :: mutd(nx,ny)     ! Most-unstable parcel dew point (C)
  REAL :: muqvmr(nx,ny)   ! Most-unstable parcel water vapor mixing
                          ! ratio (g/kg)

  INTEGER :: kpcl(nx,ny)  ! K-level of most-unstable parcel.
  DOUBLE PRECISION :: second1, second2

!-----------------------------------------------------------------------
!
! Declare external functions
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: oe,ow
! DOUBLE PRECISION, EXTERNAL :: f_walltime

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...   
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

! CALL init_walltime
! second1= f_walltime()

  DO j = 1, ny
    DO i = 1, nx

!-----------------------------------------------------------------------
!
!     Find the level between the surface and 300 mb AGL with the 
!     highest wet bulb potential temperature.
!
!-----------------------------------------------------------------------

      maxthetaw = -9999.
      kpcl(i,j) = 1

      DO k = 1,nlevel
        IF (p(i,j,1)-p(i,j,k) <= 300.) THEN ! Lowest 300 mb AGL
          tmpmaxthetaw = ow(t(i,j,k),td(i,j,k),p(i,j,k))          

          IF (tmpmaxthetaw > maxthetaw) THEN ! Highest theta-w
            maxthetaw = tmpmaxthetaw
            kpcl(i,j) = k
            mup(i,j) = p(i,j,k)
            mut(i,j) = t(i,j,k)
            muht(i,j) = ht(i,j,k)
            mutd(i,j) = td(i,j,k)
            muqvmr(i,j) = w(i,j,k)
          END IF
        END IF
      END DO ! DO k = 1,nlevel

!-----------------------------------------------------------------------
!
!     Save the height and pressure of the parcel.
!
!-----------------------------------------------------------------------

      pclpres(i,j) = mup(i,j)
      pclhgt(i,j) = muht(i,j) - ht(i,j,1) ! AGL

!-----------------------------------------------------------------------
!
!     Find the equivalent potential temperature of the parcel.
!
!-----------------------------------------------------------------------

      thepcl(i,j)=oe(mut(i,j),mutd(i,j),mup(i,j))

    END DO ! i loop
  END DO ! j loop

!-----------------------------------------------------------------------
!
!  Find the pressure and temperature of the lifted condensation
!  level (LCL).
!
!-----------------------------------------------------------------------

  CALL ptlcl2d(nx,ny,mup,mut,mutd,plcl_pbe,tlcl_pbe)

!-----------------------------------------------------------------------
!
! Find the height of the LCL.
!
!-----------------------------------------------------------------------

  CALL intrpr3d(nx,ny,nz,nlevel,p,ht,plcl_pbe,lcl_pbe)

!-----------------------------------------------------------------------
!
! Calculate the CAPE and such.
!
!-----------------------------------------------------------------------

  CALL potbe1(nx,ny,nz,nlevel,kpcl,mup,mut,muqvmr,                      &
              thepcl,plcl_pbe,tlcl_pbe,lcl_pbe,                         &
              p,ht,t,tv,td,w,                                           &
              partem,buoy,wload,mbuoy,pbesnd,mbesnd,                    &
              cin,velneg,cape,mcin,mvelneg,mcape,lfc,el,tcap,cptp)

!-----------------------------------------------------------------------
!     
! Calculate the lifted index.
!
!-----------------------------------------------------------------------

  CALL calcli1(nx,ny,nz,nlevel,thepcl,p,t,li)

!-----------------------------------------------------------------------
!     
! The end.
!
!-----------------------------------------------------------------------

  RETURN
END SUBROUTINE muindex

!########################################################################
!########################################################################
!#########                                                      #########
!#########                 SUBROUTINE MLPCLVAL                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE mlpclval(nx,ny,nz,nlevel,pmb,tc,tdc,ht,                       &
                    mlp,mlht,mlt,mltd,mlqvmr)

!-----------------------------------------------------------------------
!
! PURPOSE:
!     
! Calculate mean layer (lowest 100 mb AGL) parcel values for
! calculation of MLCAPE and related indices.
!
!-----------------------------------------------------------------------
!
! AUTHOR:
!
! Eric Kemp, 28 February 2001
! Based on correspondence with John Hart of the Storm Prediction
! Center.
!
! MODIFICATION HISTORY:
!
! 27 June 2001, Eric Kemp
! Modified code to used 3-D arrays instead of 1-D (column) arrays.
! Declared INTENT of arguments.  Added variable 'rcount' (reciprocal of
! 'count') to speed up calculations.  Formatted code to match ARPS
! Fortran 90 standards.  NOTE:  k = 1 is considered to be the surface 
! level, *not* k = 2.
!
!-----------------------------------------------------------------------
!
! USE statement
!
!-----------------------------------------------------------------------

! USE arps_be_module

!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz     ! Dimension of grid
  INTEGER, INTENT(IN) :: nlevel       ! Upper k-level for calculations

  REAL, INTENT(IN) :: pmb(nx,ny,nz)   ! Pressure (mb)
  REAL, INTENT(IN) :: tc(nx,ny,nz)    ! Temperature (C)
  REAL, INTENT(IN) :: tdc(nx,ny,nz)   ! Dew point (C)
  REAL, INTENT(IN) :: ht(nx,ny,nz)    ! Height (m)

!-----------------------------------------------------------------------
!
! Declare output arguments
!
!-----------------------------------------------------------------------
      
  REAL, INTENT(OUT) :: mlp(nx,ny)    ! Mean-layer parcel pressure (mb)
  REAL, INTENT(OUT) :: mlht(nx,ny)   ! Mean-layer parcel height (m)
  REAL, INTENT(OUT) :: mlt(nx,ny)    ! Mean-layer parcel temperature (C)
  REAL, INTENT(OUT) :: mltd(nx,ny)   ! Mean-layer parcel dew point (C)
  REAL, INTENT(OUT) :: mlqvmr(nx,ny) ! Mean-layer parcel water vapor 
                                     ! mixing ratio (g/kg)

!-----------------------------------------------------------------------
!
! Declare external functions
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: o,w,tda,wmr2td1

!-----------------------------------------------------------------------
!
! Internal variables
!
!-----------------------------------------------------------------------

  INTEGER :: k
  REAL :: theta,qvmr
  REAL :: mltheta
  REAL :: count,rcount
  INTEGER :: i,j
  REAL, PARAMETER :: mldepth_mb = 100.0

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...   
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  DO j = 1,ny
    DO i = 1,nx

!-----------------------------------------------------------------------
!
!   Initialize variables
!
!-----------------------------------------------------------------------

      count = 0
      mltheta = 0
      mlqvmr = 0

!-----------------------------------------------------------------------
!
!     Calculate average potential temperature and mixing ratio for
!     lowest 100 mb layer.
!
!-----------------------------------------------------------------------

      DO k = 1,nlevel
        theta = o(tc(i,j,k),pmb(i,j,k))
        qvmr = w(tdc(i,j,k),pmb(i,j,k))
        IF ((pmb(i,j,1)-pmb(i,j,k)) <= mldepth_mb ) THEN ! Within 100 mb 
                                                         ! of surface
          mltheta = mltheta + theta
          mlqvmr(i,j) = mlqvmr(i,j) + qvmr
          count = count + 1.
        END IF
      END DO ! DO k = 1,nlevel
      rcount = 1./count

      IF (count > 0) THEN
        mltheta = mltheta*rcount
        mlqvmr(i,j) = mlqvmr(i,j)*rcount
      ELSE
        mltheta = o(tc(i,j,1),pmb(i,j,1))
        mlqvmr(i,j) = w(tdc(i,j,1),pmb(i,j,1))
      END IF

!-----------------------------------------------------------------------
!
!     Now calculate parcel pressure, height, temperature, and
!     dew point assuming parcel is at the surface.
!
!-----------------------------------------------------------------------

      mlp(i,j) = pmb(i,j,1)
      mlht(i,j) = ht(i,j,1)
      mlt(i,j) = tda(mltheta,mlp(i,j))
      mltd(i,j) = wmr2td1(mlp(i,j),mlqvmr(i,j))

   END DO ! DO i = 2,nx-2
 END DO ! DO j = 2,ny-2

!-----------------------------------------------------------------------
!
! The end.
!
!-----------------------------------------------------------------------

  RETURN
END SUBROUTINE mlpclval


!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE MLINDEX                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE mlindex(nx,ny,nz,nlevel,p,ht,t,tv,td,w,                      &
                   partem,buoy,wload,mbuoy,pbesnd,mbesnd,               &
                   lcl_pbe,lfc,el,li,cape,mcape,cin,tcap,cptp,          & 
                   pclpres,pclhgt)

!-----------------------------------------------------------------------
!
! PURPOSE:
!     
! Calculate Convective Available Potential Energy (CAPE)
! and related indices using a parcel consisting of mean layer
! values of temperature and moisture from the lowest 100 mb
! AGL.
!
!-----------------------------------------------------------------------
!
! AUTHOR:
!
! Eric Kemp, 28 February 2001
! Based on subroutine sindex and correspondence with John Hart of
! the Storm Prediction Center.
!
! MODIFICATION HISTORY:
!
! 24 May 2001, Eric Kemp
! Changed parcel height from MSL to AGL.
!
! 27 June 2001, Eric Kemp
! Modified code to used 3-D arrays instead of 1-D (column) arrays.
! Declared INTENT of arguments.  Updated format of code to match
! ARPS Fortran 90 standards.  NOTE:  k = 1 is considered to be the 
! surface level, *not* k = 2.  Commented out call to thwxn1.
!
! 29 June 2001, Eric Kemp
! Removed variable twdf.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz      ! Dimensions of grid
  INTEGER, INTENT(IN) :: nlevel        ! Maximum k-level for calculations

  REAL, INTENT(IN) :: p(nx,ny,nz)      ! Pressure (mb)
  REAL, INTENT(IN) :: ht(nx,ny,nz)     ! Height (m)
  REAL, INTENT(IN) :: t(nx,ny,nz)      ! Temperature (C)
  REAL, INTENT(IN) :: tv(nx,ny,nz)     ! Virtual temperature (K)
  REAL, INTENT(IN) :: td(nx,ny,nz)     ! Dew point (C)
  REAL, INTENT(IN) :: w(nx,ny,nz)      ! Water vapor mixing ratio (g/kg)
  REAL, INTENT(IN) :: partem(nx,ny,nz) ! Parcel temperature (C)
  REAL, INTENT(IN) :: buoy(nx,ny,nz)   ! Dry buoyancy (Dimensionless)
  REAL, INTENT(IN) :: wload(nx,ny,nz)  ! Water loading (Dimensionless)
  REAL, INTENT(IN) :: mbuoy(nx,ny,nz)  ! Moist buoyancy (Dimensionless)
  REAL, INTENT(IN) :: pbesnd(nx,ny,nz) ! Dry potential buoyant energy 
                                       ! (J/kg)
  REAL, INTENT(IN) :: mbesnd(nx,ny,nz) ! Moist potential buoyant energy 
                                       ! (J/kg)

!-----------------------------------------------------------------------
!
! Declare output arguments
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: lcl_pbe(nx,ny)  ! Lifted condensation level height 
                                       ! (m)
  REAL, INTENT(OUT) :: lfc(nx,ny)     ! Level of free convection height 
                                      ! (m)
  REAL, INTENT(OUT) :: el(nx,ny)      ! Equilibrium level height (m)
  REAL, INTENT(OUT) :: li(nx,ny)      ! Lifted index (Celsius)
  REAL, INTENT(OUT) :: cape(nx,ny)    ! Convective available potential 
                                      ! energy (J/kg)
  REAL, INTENT(OUT) :: mcape(nx,ny)   ! Moist convective available 
                                      ! potential energy (J/kg)
  REAL, INTENT(OUT) :: cin(nx,ny)     ! Convective inhibition (J/kg)
  REAL, INTENT(OUT) :: tcap(nx,ny)    ! Lid strength (K)
  REAL, INTENT(OUT) :: cptp(nx,ny)    ! Cape20
  REAL, INTENT(OUT) :: pclpres(nx,ny) ! Parcel pressure (mb)
  REAL, INTENT(OUT) :: pclhgt(nx,ny)  ! Parcel height (m AGL)

!-----------------------------------------------------------------------
!
! Internal variables
!
!-----------------------------------------------------------------------

  REAL :: plcl_pbe(nx,ny) ! Lifted condensation level pressure (mb)
  REAL :: tlcl_pbe(nx,ny) ! Lifted condensation level temperature (C)
  REAL :: thepcl(nx,ny)   ! Equivalent potential temperature of parcel
                          ! (C).
  REAL :: mcin(nx,ny)    ! Moist convective inhibition (J/kg)
  REAL :: velneg(nx,ny)   ! Velocity from negative dry buoyancy (m/s)
  REAL :: mvelneg(nx,ny)  ! Velocity from negative moist buoyancy (m/s)

  REAL :: mlp(nx,ny)      ! Mean-layer parcel pressure (mb)
  REAL :: mlht(nx,ny)     ! Mean-layer parcel height (m)
  REAL :: mlt(nx,ny)      ! Mean-layer parcel temperature (C)
  REAL :: mltd(nx,ny)     ! Mean-layer parcel dew point (C)
  REAL :: mlqvmr(nx,ny)   ! Mean-layer water vapor mixing ratio (g/kg)

  INTEGER :: i,j,k
  INTEGER :: kpcl(nx,ny)  ! K-level of parcel

  DOUBLE PRECISION :: second1, second2

!-----------------------------------------------------------------------
!
! Declare external functions
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: oe
! DOUBLE PRECISION, EXTERNAL :: f_walltime

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...   
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

!-----------------------------------------------------------------------
!
! Determine the mean layer temperature and moisture values for the
! lowest 100 mb.
!
!-----------------------------------------------------------------------

  CALL mlpclval(nx,ny,nz,nlevel,p,t,td,ht,                              &
                mlp,mlht,mlt,mltd,mlqvmr)

!-----------------------------------------------------------------------
!
! Save the height and pressure of the parcel.
!
!-----------------------------------------------------------------------

  DO j = 1,ny
    DO i = 1,nx

      pclpres(i,j) = mlp(i,j)
      pclhgt(i,j) = mlht(i,j) - ht(i,j,1) ! AGL
      kpcl(i,j) = 1

!-----------------------------------------------------------------------
!
!     Find the equivalent potential temperature of the parcel.
!
!-----------------------------------------------------------------------

      thepcl(i,j)=oe(mlt(i,j),mltd(i,j),mlp(i,j))

    END DO ! i loop
  END DO ! j loop

!-----------------------------------------------------------------------
!
! Find the pressure and temperature of the lifted condensation
! level (LCL).
!
!-----------------------------------------------------------------------

  CALL ptlcl2d(nx,ny,mlp,mlt,mltd,plcl_pbe,tlcl_pbe)

!-----------------------------------------------------------------------
!
! Find the height of the LCL.
!
!-----------------------------------------------------------------------

  CALL intrpr3d(nx,ny,nz,nlevel,p,ht,plcl_pbe,lcl_pbe)

!-----------------------------------------------------------------------
!
! Calculate the CAPE and such.
!
!-----------------------------------------------------------------------

  CALL potbe1(nx,ny,nz,nlevel,kpcl,mlp,mlt,mlqvmr,                      &
              thepcl,plcl_pbe,tlcl_pbe,lcl_pbe,                         &
              p,ht,t,tv,td,w,                                           &
              partem,buoy,wload,mbuoy,pbesnd,mbesnd,                    &
              cin,velneg,cape,mcin,mvelneg,mcape,lfc,el,tcap,cptp)

!-----------------------------------------------------------------------
!     
! Calculate the lifted index.
!
!-----------------------------------------------------------------------

  CALL calcli1(nx,ny,nz,nlevel,thepcl,p,t,li)

!-----------------------------------------------------------------------
!     
! The end.
!
!-----------------------------------------------------------------------

  RETURN
END SUBROUTINE mlindex

!########################################################################
!########################################################################
!#########                                                      #########
!#########                SUBROUTINE SINDEX1                    #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE sindex1(nx,ny,nz,nlevel,p,ht,t,tv,td,w,                      &
                   partem,buoy,wload,mbuoy,pbesnd,mbesnd,               &
                   lcl_pbe,lfc,el,li,cape,mcape,cin,tcap,cptp)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Calculate Convective Available Potential Energy (CAPE) and related
! indices in each column of ARPS grid.
!
!-----------------------------------------------------------------------
!
!
! AUTHOR: Keith Brewster
! April, 1995   Based on OLAPS, hence LAPS, version of same.
!
! MODIFICATION HISTORY:
! 3/11/1996  Cleaned-up, removed OLAPS artifacts.
! 5/13/1996  Added cap strength.
!
! 27 June 2001, Eric Kemp
! Modified code to used 3-D instead of 1-D (column) arrays.  Declared
! INTENT of arguments.  Updated documentation and modified format of
! code to match ARPS Fortran 90 standards.  NOTE:  k = 1 is considered 
! to be the surface level, *not* k = 2.  Commented out call to
! thwxn1.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations.
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz    ! Dimensions of grid.
  INTEGER, INTENT(IN) :: nlevel      ! Maximum k-level for calculations.

  REAL, INTENT(IN) :: p(nx,ny,nz)    ! Pressure (mb).
  REAL, INTENT(IN) :: ht(nx,ny,nz)   ! Height (m AGL).
  REAL, INTENT(IN) :: t(nx,ny,nz)    ! Temperature (C).
  REAL, INTENT(IN) :: tv(nx,ny,nz)   ! Virtual temperature (K).
  REAL, INTENT(IN) :: td(nx,ny,nz)   ! Dew point (C).
  REAL, INTENT(IN) :: w(nx,ny,nz)    ! Water vapor mixing ratio (g/kg).

!-----------------------------------------------------------------------
!
! Declare output arguments
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: partem(nx,ny,nz)  ! Parcel temperature (C)
  REAL, INTENT(OUT) :: buoy(nx,ny,nz)    ! Dry buoyancy (Dimensionless)
  REAL, INTENT(OUT) :: wload(nx,ny,nz)   ! Water loading (Dimensionless)
  REAL, INTENT(OUT) :: mbuoy(nx,ny,nz)   ! Moist buoyancy (Dimensionless)
  REAL, INTENT(OUT) :: pbesnd(nx,ny,nz)  ! Dry potential buoyant energy 
                                         ! (J/kg)
  REAL, INTENT(OUT) :: mbesnd(nx,ny,nz)  ! Moist potential buoyant energy 
                                         ! (J/kg)

  REAL, INTENT(OUT) :: lcl_pbe(nx,ny)  ! Lifted condensation level height 
                                       ! (m)
  REAL, INTENT(OUT) :: lfc(nx,ny)      ! Level of free convection height 
                                       ! (m)
  REAL, INTENT(OUT) :: el(nx,ny)       ! Equilibrium level height (m)
  REAL, INTENT(OUT) :: li(nx,ny)       ! Lifted index (Celsius)
  REAL, INTENT(OUT) :: cape(nx,ny)     ! Convective available potential 
                                       ! energy (J/kg)
  REAL, INTENT(OUT) :: mcape(nx,ny)    ! Moist convective available 
                                       ! potential energy (J/kg)
  REAL, INTENT(OUT) :: cin(nx,ny)      ! Convective inhibition (J/kg)
  REAL, INTENT(OUT) :: tcap(nx,ny)     ! Lid strength (K)
  REAL, INTENT(OUT) :: cptp(nx,ny)     ! CPTP

!-----------------------------------------------------------------------
!
! Internal variables
!
!-----------------------------------------------------------------------

  REAL :: mcin(nx,ny)     ! Moist convective inhibition (J/kg)
  REAL :: plcl_pbe(nx,ny) ! Lifted condensation level pressure (mb)
  REAL :: tlcl_pbe(nx,ny) ! Lifted condensation level temperature (C)
  REAL :: thepcl(nx,ny)   ! Equivalent potential temperature of parcel
                          ! (C).
  REAL :: velneg(nx,ny)   ! Velocity from negative dry buoyancy (m/s)
  REAL :: mvelneg(nx,ny)  ! Velocity from negative moist buoyancy (m/s)

  INTEGER :: i,j
  INTEGER :: kpcl(nx,ny)  ! k-index of parcel.

  DOUBLE PRECISION :: second1, second2

!-----------------------------------------------------------------------
!
! Declare external functions.
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: oe

! REAL :: psfc(nx,ny)     ! ehcho
  INTEGER :: kkk,k        ! ehcho
! DOUBLE PRECISION, EXTERNAL :: f_walltime

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

!-----------------------------------------------------------------------
!
! Find the equivalent potential temperature of the parcel.
!
!-----------------------------------------------------------------------

! CALL init_walltime
! second1 = f_walltime()
  

! DO j = 1,ny
!   DO i = 1,nx
!     kkk=1
!     DO k= 1,nz
!       psfc(i,j)=1003.0
!       if (psfc(i,j).ge.p(i,j,k)) then
!          kkk = 1
!          goto 55
!       endif
!     ENDDO  
!     55 continue
!        print*, 'kkk=',kkk 
!    ENDDO
!  ENDDO
  kkk = 1
  

  DO j = 1,ny
    DO i = 1,nx

      kpcl(i,j) = 1

      thepcl(i,j)=oe(t(i,j,kkk),td(i,j,kkk),p(i,j,kkk))

    END DO ! i loop
  END DO ! j loop

!-----------------------------------------------------------------------
!
! Find the pressure and temperature of the lifted condensation
! level (LCL).
!
!-----------------------------------------------------------------------

  CALL ptlcl2d(nx,ny,p(:,:,kkk),t(:,:,kkk),td(:,:,kkk),plcl_pbe,tlcl_pbe)

!-----------------------------------------------------------------------
!
! Find height of LCL
!
!-----------------------------------------------------------------------

  CALL intrpr3d(nx,ny,nz,nlevel,p,ht,plcl_pbe,lcl_pbe)

!-----------------------------------------------------------------------
!
!  Calculate the CAPE and such
!
!-----------------------------------------------------------------------

  CALL potbe1(nx,ny,nz,nlevel,kpcl,p(:,:,kkk),t(:,:,kkk),w(:,:,kkk),          &
             thepcl,plcl_pbe,tlcl_pbe,lcl_pbe,                          &
             p,ht,t,tv,td,w,                                            &
             partem,buoy,wload,mbuoy,pbesnd,mbesnd,                     &
             cin,velneg,cape,mcin,mvelneg,mcape,lfc,el,tcap,cptp)

!-----------------------------------------------------------------------
!
!  Calculate Lifted Index
!
!-----------------------------------------------------------------------

  CALL calcli1(nx,ny,nz,nlevel,thepcl,p,t,li)

!-----------------------------------------------------------------------
!
!  The end.
!
!-----------------------------------------------------------------------

  RETURN
END SUBROUTINE sindex1

!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE POTBE1                   #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################
 
SUBROUTINE potbe1(nx,ny,nz,nlevel,kpcl,pmean,tmean,wmean,               &
                  blthte,plcl,tlcl,lcl,                                 &
                  p,ht,t,tv,td,w,                                       &
                  partem,buoy,wload,mbuoy,pbesnd,mbesnd,                &
                  pbeneg,velneg,pos_max,                                &
                  mbeneg,mvelneg,mpos_max,lfc,el,tcap,cptp)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Calculate Convective Available Potential Energy (CAPE) and related
! indices in each column of ARPS grid.
!
!-----------------------------------------------------------------------
!
! AUTHOR: Keith Brewster
! February, 1994  Based on OLAPS, hence LAPS, version of same.
!                 from FSL, by Steve Albers 1991
!
! MODIFICATION HISTORY:
! 3/11/1996  Cleaned-up, removed OLAPS artifacts.
!
! 27 June 2001, Eric Kemp
! Modified code to use 3-D instead of 1-D (column) arrays.  Declared
! INTENT of arguments.  Modified code to calculate CAPE, CIN, etc.
! using thermodynamic values of the parcel (variables 'tmean', 'pmean', 
! etc.), rather than using values at the surface -- this allows for 
! calculation of MUCAPE and MLCAPE based on the parcel data passed to the 
! subroutine.  Updated documentation and format of code to match ARPS 
! Fortran 90 standards.  NOTE:  k = 1 is considered to be the surface 
! level, *not* k = 2.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments.
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz      ! Dimensions of grid
  INTEGER, INTENT(IN) :: nlevel        ! Upper k-level for calculations
  INTEGER, INTENT(IN) :: kpcl(nx,ny)   ! k-level of parcel

  REAL, INTENT(IN) :: pmean(nx,ny)     ! Parcel pressure (mb)
  REAL, INTENT(IN) :: tmean(nx,ny)     ! Parcel temperature (C)
  REAL, INTENT(IN) :: wmean(nx,ny)     ! Parcel water vapor mixing ratio 
                                       ! (g/kg)
  REAL, INTENT(IN) :: blthte(nx,ny)    ! Parcel equivalent potential 
                                       ! temperature (C)
  REAL, INTENT(IN) :: plcl(nx,ny)      ! Lifted condensation level 
                                       ! pressure (mb)
  REAL, INTENT(IN) :: tlcl(nx,ny)      ! Lifted condensation level 
                                       ! temperature (C)
  REAL, INTENT(IN) :: lcl(nx,ny)       ! Lifted condensation level height 
                                       ! (m)
  REAL, INTENT(IN) :: p(nx,ny,nz)      ! Pressure (mb)
  REAL, INTENT(IN) :: ht(nx,ny,nz)     ! Height (m)
  REAL, INTENT(IN) :: t(nx,ny,nz)      ! Temperature (C)
  REAL, INTENT(IN) :: tv(nx,ny,nz)     ! Virtual temperature (K)
  REAL, INTENT(IN) :: td(nx,ny,nz)     ! Dew point (C)
  REAL, INTENT(IN) :: w(nx,ny,nz)      ! Water vapor mixing ratio (g/kg)

!-----------------------------------------------------------------------
!
! Declare ouput arguments.
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: partem(nx,ny,nz) ! Parcel temperature (C)
  REAL, INTENT(OUT) :: buoy(nx,ny,nz)   ! Dry buoyancy (Dimensionless)
  REAL, INTENT(OUT) :: wload(nx,ny,nz)  ! Water loading (Dimensionless)
  REAL, INTENT(OUT) :: mbuoy(nx,ny,nz)  ! Moist buoyancy (Dimensionless)
  REAL, INTENT(OUT) :: pbesnd(nx,ny,nz) ! Dry potential buoyant energy 
                                        ! (J/kg)
  REAL, INTENT(OUT) :: mbesnd(nx,ny,nz) ! Moist potential buoyant energy 
                                        ! (J/kg)
  REAL, INTENT(OUT) :: pbeneg(nx,ny)    ! Convective inhibition (J/kg)
  REAL, INTENT(OUT) :: velneg(nx,ny)    ! Velocity from negative dry 
                                        ! buoyancy (m/s)
  REAL, INTENT(OUT) :: pos_max(nx,ny)   ! Convective available potential 
                                        ! energy (J/kg)
  REAL, INTENT(OUT) :: mbeneg(nx,ny)    ! Moist convective inhibition 
                                        ! (J/kg)
  REAL, INTENT(OUT) :: mvelneg(nx,ny)   ! Velocity from negative moist 
                                        ! buoyancy (m/s)
  REAL, INTENT(OUT) :: mpos_max(nx,ny)  ! Moist convective available 
                                        ! potential energy (J/kg)
  REAL, INTENT(OUT) :: lfc(nx,ny)       ! Level of free convection height 
                                        ! (m)
  REAL, INTENT(OUT) :: el(nx,ny)        ! Equilibrium level height (m)
  REAL, INTENT(OUT) :: tcap(nx,ny)      ! Lid strength (K)
  REAL, INTENT(OUT) :: cptp(nx,ny)      ! CPTP

!-----------------------------------------------------------------------
!
! Declare parameters.
!
!-----------------------------------------------------------------------

  REAL, PARAMETER :: g = 9.80665
  REAL, PARAMETER :: gamma = .009760 ! Dry Adiabatic Lapse Rate Deg/m

!-----------------------------------------------------------------------
!
! Declare external functions.
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: tsa_fast,tctotv1 

  REAL, EXTERNAL :: f_mrsat
  
!-----------------------------------------------------------------------
!
! Declare miscellaneous internal variables.
!
!-----------------------------------------------------------------------

  INTEGER :: n,nel
  REAL :: deltah,delta_ht_dry,delta_ht_wet
  REAL :: sntlcl,buoy_lcl,wsat,partv
  REAL :: nbe_min,pbe_wet,pbe_dry,pos_area   
  REAL :: wlow,htzero,adjeng, denom

  INTEGER :: i,j
  LOGICAL :: el_check
  REAL ::  cape20(nx,ny)

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

!-----------------------------------------------------------------------
!
! Reset output variables.
!
! These should be the same as what is assigned
! no positive area found.  They are limited in
! range to allow for contouring when positive
! areas exist in some columns of a domain and
! not in others.
!
!-----------------------------------------------------------------------

  pbeneg(:,:)=-400.
  velneg(:,:)=20.
  pos_max(:,:)=0.
  mbeneg(:,:)=-400.
  mvelneg(:,:)=20.
  mpos_max(:,:)=0.
  lfc(:,:)=10000.
  el(:,:)=0.
  tcap(:,:)=0.
  cape20(:,:)=0.

  DO j = 1,ny
    DO i = 1,nx

!-----------------------------------------------------------------------
!
!     Initialize parcel path arrays.
!  
!-----------------------------------------------------------------------

      partem(i,j,1) = tmean(i,j)
      buoy(i,j,:) = 0.
      wload(i,j,:) = 0.
      mbuoy(i,j,:) = 0.  
      pbesnd(i,j,:) = 0.
      mbesnd(i,j,:) = 0.

!-----------------------------------------------------------------------
!
!     Calculate dry buoyancy, water loading, and moist buoyancy.
!  
!-----------------------------------------------------------------------
  
      DO n = kpcl(i,j)+1, nlevel
        deltah = ht(i,j,n) - ht(i,j,n-1)

        IF (plcl(i,j) < p(i,j,n-1)) THEN ! lower level is below LCL
          IF(plcl(i,j) < p(i,j,n)) THEN ! upper level is below LCL

!-----------------------------------------------------------------------
!
!           Levels are below LCL - dry adiabatic.
!  
!-----------------------------------------------------------------------

            partem(i,j,n)=partem(i,j,n-1)-gamma*deltah
            partv=tctotv1(partem(i,j,n),wmean(i,j))
            buoy(i,j,n)=(partv-tv(i,j,n))/tv(i,j,n)
            pbesnd(i,j,n)=pbesnd(i,j,n-1)+g*0.5*(buoy(i,j,n)+        &
                          buoy(i,j,n-1))*deltah
            wload(i,j,n)=0.
            mbuoy(i,j,n)=buoy(i,j,n)
            mbesnd(i,j,n)=pbesnd(i,j,n)
            IF((pmean(i,j)-p(i,j,n)) < 300.) THEN 
              tcap(i,j)=AMAX1(tcap(i,j),(tv(i,j,n)-partv))
            END IF
          ELSE ! Upper level is above LCL

!-----------------------------------------------------------------------
!    
!           Bracketing case around LCL - dry adiabatic part.
!
!-----------------------------------------------------------------------

            delta_ht_dry = lcl(i,j) - ht(i,j,n-1)

            CALL intrpr(nz,nlevel,p(i,j,:),tv(i,j,:),plcl(i,j),sntlcl)
            partv=tctotv1(tlcl(i,j),wmean(i,j)) 
            buoy_lcl=(partv-sntlcl)/sntlcl
            pbe_dry=g*0.5*(buoy_lcl+buoy(i,j,n-1))*delta_ht_dry
            IF((pmean(i,j)-plcl(i,j)) < 300.) THEN 
              tcap(i,j)=AMAX1(tcap(i,j),(sntlcl-partv))
            END IF

!-----------------------------------------------------------------------
!
!           Bracketing case around LCL - moist adiabatic part.
!
!-----------------------------------------------------------------------

            delta_ht_wet=deltah-delta_ht_dry

            partem(i,j,n) = tsa_fast(blthte(i,j),p(i,j,n))

            wsat=1000.*f_mrsat( p(i,j,n)*100., partem(i,j,n)+273.15 )
            partv=tctotv1(partem(i,j,n),wsat)
            buoy(i,j,n)=(partv-tv(i,j,n))/tv(i,j,n)
            pbe_wet = g*0.5*(buoy(i,j,n)+buoy_lcl)*delta_ht_wet
            pbesnd(i,j,n)=pbesnd(i,j,n-1) + pbe_dry + pbe_wet

            wload(i,j,n)=0.001*(wmean(i,j)-wsat) 
            mbuoy(i,j,n)=buoy(i,j,n) - wload(i,j,n)
            pbe_wet = g*0.5*(mbuoy(i,j,n)+buoy_lcl)*delta_ht_wet
            mbesnd(i,j,n)=mbesnd(i,j,n-1) + pbe_dry + pbe_wet
            IF((pmean(i,j)-plcl(i,j)) < 300.) THEN 
              tcap(i,j)=AMAX1(tcap(i,j),(tv(i,j,n)-partv))
            END IF
          END IF ! Upper level below LCL (Dry or bracket)

        ELSE ! Lower Level is above LCL

!-----------------------------------------------------------------------
!
!         Levels above LCL - moist adiabatic.
!
!-----------------------------------------------------------------------

          partem(i,j,n) = tsa_fast(blthte(i,j),p(i,j,n))

          wsat=1000.*f_mrsat( p(i,j,n)*100., partem(i,j,n)+273.15 )  
          partv=tctotv1(partem(i,j,n),wsat)  
          buoy(i,j,n)=(partv-tv(i,j,n))/tv(i,j,n)  
          pbesnd(i,j,n)=pbesnd(i,j,n-1)+                              &
                        g*0.5*(buoy(i,j,n)+buoy(i,j,n-1))*deltah
          wload(i,j,n)=0.001*(wmean(i,j)-wsat) 
          mbuoy(i,j,n)=buoy(i,j,n) - wload(i,j,n) 
          mbesnd(i,j,n)=mbesnd(i,j,n-1)+                              &
                      g*0.5*(mbuoy(i,j,n)+mbuoy(i,j,n-1))*deltah
          IF((pmean(i,j)-p(i,j,n)) < 300.) THEN 
            tcap(i,j)=AMAX1(tcap(i,j),(tv(i,j,n)-partv))
          END IF
        END IF
      END DO

!-----------------------------------------------------------------------
!
!     Determine energy extrema (i.e., CAPE and CIN).
!     Find heights with neutral buoyancy.
!
!-----------------------------------------------------------------------

      pos_area=0.
      nbe_min=0. 
      DO n = kpcl(i,j)+1, nlevel

        IF ((buoy(i,j,n)*buoy(i,j,n-1)) < 0.) THEN
          wlow=buoy(i,j,n)/(buoy(i,j,n)-buoy(i,j,n-1))
          htzero=ht(i,j,n)*(1.-wlow) + wlow*ht(i,j,n-1)
          deltah=htzero-ht(i,j,n-1)
          adjeng=pbesnd(i,j,n-1)+g*0.5*buoy(i,j,n-1)*deltah
          IF (p(i,j,n) >= 500.)  THEN
            nbe_min=AMIN1(adjeng,nbe_min)
          END IF

          pos_area=adjeng-nbe_min
          pos_max(i,j)=AMAX1(pos_area,pos_max(i,j))

        END IF
!ehcho
          IF ( t(i,j,n) .ge. -20. .and.  t(i,j,n) .le. 0. .and. buoy(i,j,n-1) .gt. 0. ) THEN
          cape20(i,j)=cape20(i,j)+g*0.5*buoy(i,j,n-1)*deltah
!         write(*,18)  n, t(i,j,n), cape20(i,j), buoy(i,j,n-1)
!  18     FORMAT(I3, 2x, F5.1, 2x, F6.1, 2x, F8.4)
          ENDIF
!ehcho

      END DO

!-----------------------------------------------------------------------
!
!     Case when equilibrium level is above top of domain.
!
!-----------------------------------------------------------------------

      pos_area=pbesnd(i,j,nlevel)-nbe_min
      pos_max(i,j)=AMAX1(pos_area,pos_max(i,j))

!-----------------------------------------------------------------------
!
!     At least one region of positive area in sounding.  Make sure 
!     there is at least 1 J/kg to avoid some round-off errors 
!     especially near LCL.  Also, calculate CIN and downward velocity.
!
!-----------------------------------------------------------------------

      IF (pos_max(i,j) > 1.0) THEN
        pbeneg(i,j)=AMAX1(nbe_min,-400.)
        velneg(i,j)=SQRT(2.0*ABS(pbeneg(i,j)))
        velneg(i,j)=AMIN1(velneg(i,j),20.)
      ELSE ! Case when no positive area exists anywhere in sounding
        pos_max(i,j)=0.0
        pbeneg(i,j) =-400.
        velneg(i,j) = 20.
      END IF
  
!-----------------------------------------------------------------------
!
!     Determine energy extrema for moist buoyancy (i.e, moist CAPE and
!     moist CIN).  Find heights with neutral buoyancy.
!  
!-----------------------------------------------------------------------

      pos_area=0.
      nbe_min=0.

      DO n = kpcl(i,j)+1, nlevel    
        IF((mbuoy(i,j,n)*mbuoy(i,j,n-1)) < 0.) THEN
          wlow=mbuoy(i,j,n)/(mbuoy(i,j,n)-mbuoy(i,j,n-1))
          htzero=ht(i,j,n)*(1.-wlow) + wlow*ht(i,j,n-1)
          deltah=htzero-ht(i,j,n-1)
          adjeng=mbesnd(i,j,n-1)+g*0.5*mbuoy(i,j,n-1)*deltah

          IF (p(i,j,n) >= 500.)  THEN
            nbe_min=AMIN1(adjeng,nbe_min)
          END IF
  
          pos_area=adjeng-nbe_min
          mpos_max(i,j)=AMAX1(pos_area,mpos_max(i,j))
        END IF   
      END DO

!-----------------------------------------------------------------------
!   
!     Case when equilibrium level is above top of domain.
!
!-----------------------------------------------------------------------

      pos_area=mbesnd(i,j,nlevel)-nbe_min
      mpos_max(i,j)=AMAX1(pos_area,mpos_max(i,j))

!-----------------------------------------------------------------------
!
!     At least one region of positive area in sounding.  Make sure 
!     there is at least 1 J/kg to spurious positive energy due to 
!     round off.  Also, calculate moist CIN and downward velocity.
!
!-----------------------------------------------------------------------

      IF (mpos_max(i,j) > 1.0) THEN
        mbeneg(i,j)=AMAX1(nbe_min,-400.)
        mvelneg(i,j)=SQRT(2.0*ABS(pbeneg(i,j)))
        mvelneg(i,j)=AMIN1(mvelneg(i,j),20.)
      ELSE ! Case when no positive area exists anywhere in sounding
        mpos_max(i,j)=0.0
        mbeneg(i,j) =-400.
        mvelneg(i,j) = 20.
      END IF

!-----------------------------------------------------------------------
!
!     Case when equilibrium level is above top of domain
!
!-----------------------------------------------------------------------

      mpos_max(i,j) = MAX(mpos_max(i,j),(mbesnd(i,j,nlevel) - nbe_min))

!-----------------------------------------------------------------------
!  
!     Find EL and LFC.
!     OLD:  Units are set to km ASL.
!     NEW:  Units set to m MSL.
!
!-----------------------------------------------------------------------

      IF(pos_max(i,j) > 1.0) THEN
        IF(buoy(i,j,nlevel) > 0.) THEN
          nel=nlevel
          el(i,j)=ht(i,j,nlevel)
        ELSE
          DO n = nlevel-1, kpcl(i,j)+1, -1
            IF(buoy(i,j,n) > 0.) EXIT
          END DO
          1201     CONTINUE
          nel=n
          denom = buoy(i,j,n+1) - buoy(i,j,n)
          IF (ABS(denom) < 1.0E-10) THEN
            wlow = 1.0
          ELSE
            wlow=buoy(i,j,n+1) / denom
          END IF
          el(i,j)=(ht(i,j,n+1)*(1.-wlow) + ht(i,j,n)*wlow)
        END IF

        DO n=nel, kpcl(i,j), -1 
          IF(buoy(i,j,n) < 0.) EXIT
        END DO
        1301   CONTINUE

        IF(n > 0) THEN
          denom = buoy(i,j,n+1) - buoy(i,j,n)
          IF (ABS(denom) < 1.0E-10) THEN
            wlow = 1.0
          ELSE
            wlow=buoy(i,j,n+1)/denom
          END IF
          lfc(i,j)=ht(i,j,n+1)*(1.-wlow) + ht(i,j,n)*wlow
        ELSE
          lfc(i,j)=ht(i,j,1)
        END IF

      ELSE
        el(i,j)=0.
        lfc(i,j)=10000.
      END IF
      lfc(i,j)=AMIN1(lfc(i,j),10000.)

    END DO ! i = 2,nx-2
  END DO ! j = 2,ny-2


!ehcho
  cptp(:,:)   = 0.0
  DO i = 1, nx
  DO j = 1, ny
  el_check = .true.
    DO n = nz,1,-1
       if ( pbesnd(i,j,n) .gt. 0.0 .and. el_check ) then
           el_check = .false. 
           nel = n
       endif
    ENDDO
     IF ( tlcl(i,j) .ge. -10.0 .and. t(i,j,nel) .le. -20.0 ) then
       cptp(i,j)=(-19.0 - t(i,j,nel) ) * (cape20(i,j) - 100. ) / 100. !!! 100->200
!      print*,tlcl(i,j),t(i,j,nel),cape20(i,j),cptp(i,j)
     ENDIF
  ENDDO
  ENDDO
!ehcho
!-----------------------------------------------------------------------
!
! The end.
!
!-----------------------------------------------------------------------

  RETURN  
END SUBROUTINE potbe1

!########################################################################
!########################################################################
!#########                                                      #########
!#########                    FUNCTION TCTOTV1                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################
 
REAL FUNCTION tctotv1(tt,ww)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Virtual Temperature
!
! Given T in Celsius and mixing ratio in g/kg
! find the virtual temperature.
!
!-----------------------------------------------------------------------
!
!
! AUTHOR: Keith Brewster
! April, 1995   Based on OLAPS, hence LAPS, version of same.
!
! MODIFICATION HISTORY:
!
! 27 June 2001, Eric Kemp
! Declared INTENT of arguments and added documentation.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare arguments.
!
!-----------------------------------------------------------------------

  REAL, INTENT(IN) :: tt ! Temperature in Celsius
  REAL, INTENT(IN) :: ww ! Water vapor mixing ratio (g/kg)

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!  
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  tctotv1=(tt+273.15)*(1.+0.0006*ww)
  RETURN
END FUNCTION tctotv1

!########################################################################
!########################################################################
!#########                                                      #########
!#########                   SUBROUTINE THWXN1                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################
  
SUBROUTINE thwxn1(nx,ny,nz,nlevel,p,ht,t,td,elev,twdf)

!-----------------------------------------------------------------------
!
! PURPOSE:
! 
! Calculates maximum wet-bulb potential temperature difference in
! lowest 3 km above parcel level.
!
!-----------------------------------------------------------------------
!
!
! AUTHOR: Keith Brewster
! April, 1995   Based on OLAPS, hence LAPS, version of same.
!
! MODIFICATION HISTORY:
! 3/11/1996  Cleaned-up, removed OLAPS artifacts.
!
! 27 June 2001, Eric Kemp
! Modified code to used 3-D arrays instead of 1-D (column) arrays.
! NOTE:  k = 1 is considered to be the surface level, *not* k = 2.
! Declared INTENT of arguments.  Updated documentation.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations.
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Input variables
!  
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz     ! Dimensions of grid
  INTEGER, INTENT(IN) :: nlevel       ! Upper k-level for calculations

  REAL, INTENT(IN) :: p(nx,ny,nz)     ! Pressure (mb)
  REAL, INTENT(IN) :: ht(nx,ny,nz)    ! Height (m)
  REAL, INTENT(IN) :: t(nx,ny,nz)     ! Temperature (C)
  REAL, INTENT(IN) :: td(nx,ny,nz)    ! Dew point (C)
  REAL, INTENT(IN) :: elev(nx,ny)     ! Parcel height (m)

!-----------------------------------------------------------------------
!
! Output variables
!  
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: twdf(nx,ny)     ! Max. wet-bulb potential 
                                       ! temperature difference (K)

!-----------------------------------------------------------------------
!
! External functions
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: oe,tsa_fast

!-----------------------------------------------------------------------
!
! Misc internal variables
!
!-----------------------------------------------------------------------

  INTEGER :: n
  REAL :: h3km,thaec,thw,twx,twn
  INTEGER :: i,j

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  DO j = 1,ny
    DO i = 1,nx
      twx=-999.
      twn=999.  
      h3km=elev(i,j)+3000.
      DO n=1,nlevel
        IF(ht(i,j,n) >= elev(i,j)) THEN
          IF(ht(i,j,n) > h3km) EXIT
          thaec=oe(t(i,j,n),td(i,j,n),p(i,j,n))
          thw=tsa_fast(thaec,1000.)
          twx=AMAX1(twx,thw)
          twn=AMIN1(twn,thw)
        END IF
      END DO
      101 CONTINUE

!-----------------------------------------------------------------------
!
!     Find difference between max and min
!
!-----------------------------------------------------------------------

      twdf(i,j)=twx-twn
    END DO ! DO i = 2,nx-2
  END DO ! DO j = 2,ny-2

  RETURN   
END SUBROUTINE thwxn1

!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE CALCLI1                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################
 
SUBROUTINE calcli1(nx,ny,nz,nlevel,thepcl,p,t,li)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Calculate lifted index in each ARPS column.
!
!-----------------------------------------------------------------------
!
! AUTHOR: Keith Brewster
! April, 1995   Based on OLAPS, hence LAPS, version of same.
!
! MODIFICATION HISTORY:
! 3/11/1996  Cleaned-up, removed OLAPS artifacts.
!
! 27 June 2001, Eric Kemp
! Modified to used 3-D arrays instead of 1-D (column) arrays.
! NOTE:  k = 1 is considered to be the surface level, *not* k = 2.
! Declared INTENT of arguments.  Updated documentation.
!
!-----------------------------------------------------------------------
!
! Force explict declarations.
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!  
! Input variables
!  
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz      ! Dimensions of grid.
  INTEGER, INTENT(IN) :: nlevel        ! Upper k-level for calculations

  REAL, INTENT(IN) :: thepcl(nx,ny)    ! Equivalent potential temperature 
                                       ! of parcel (C).
  REAL, INTENT(IN) :: p(nx,ny,nz)      ! Pressure (mb)
  REAL, INTENT(IN) :: t(nx,ny,nz)      ! Temperature (C).

!-----------------------------------------------------------------------
!
! Output variable
!  
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: li (nx,ny)       ! Lifted index (C).

!-----------------------------------------------------------------------
!
! External Functions
!  
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: tsa_fast

!-----------------------------------------------------------------------
!
! Misc internal variables
!
!-----------------------------------------------------------------------

  INTEGER :: n
  REAL :: dp,wlow,t500,par500
  INTEGER :: i,j

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  DO j = 1,ny
    DO i = 1,nx

      DO n=2,nlevel-1
        IF( p(i,j,n) <= 500.) EXIT
      END DO
      101 CONTINUE
      dp=ALOG(p(i,j,n-1)/p(i,j,n))
      wlow=ALOG(500./p(i,j,n))/dp 
      t500=t(i,j,n)*(1.-wlow) + t(i,j,n-1)*wlow
      par500=tsa_fast(thepcl(i,j),500.)

      li(i,j)=t500-par500

    END DO ! i = 2,nx-2
  END DO ! j = 2,ny-2
  RETURN
END SUBROUTINE calcli1

!########################################################################
!########################################################################
!#########                                                      #########
!#########                   FUNCTION WMR2TD1                   #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################
 
REAL FUNCTION wmr2td1(pres,wmr)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Convert water vapor mixing ratio to dew point (C).
!
!-----------------------------------------------------------------------
!
!
! AUTHOR: Keith Brewster
! April, 1995   Based on GEMPAK routine of same name.
!
! MODIFICATION HISTORY:
!
! 27 June 2001, Eric Kemp.
! Declared INTENT of arguments.  Updated documentation.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Declare input arguments.
!
!-----------------------------------------------------------------------

  REAL, INTENT(IN) :: pres              ! Pressure (mb)
  REAL, INTENT(IN) :: wmr               ! Water vapor mixing ratio (g/kg)

!-----------------------------------------------------------------------
!
! Declare internal variables.
!
!-----------------------------------------------------------------------

  REAL :: wkgkg,e,evap

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
  
  wkgkg = 0.001 * wmr
  wkgkg = AMAX1(wkgkg,0.00005)
  e= (pres*wkgkg) / (0.62197 + wkgkg)
  evap = e /(1.001 + (( pres - 100.) /900.) * 0.0034)
  wmr2td1 = ALOG(evap/6.112) * 243.5 /( 17.67 - ALOG (evap/6.112))

  RETURN
END FUNCTION wmr2td1   

!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE ptlcl2d                  #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE ptlcl2d(nx,ny,p,t,td,pc,tc)

!-----------------------------------------------------------------------
!     
! PURPOSE:
!
! Estimate pressure (mb) and temperature (C) at the lifted condensation
! level given the initial pressure (mb), temperature (C), and dew 
! point (C) of the parcel.  The approximation is that lines of constant
! potential temperature and constant mixing ratio are straight on the
! Skew T/Log P chart.
!
!-----------------------------------------------------------------------
!
! AUTHOR:
!
! Eric Kemp, 27 June 2001
! Based on subroutine ptlcl by Baker and Schlatter.
!
!-----------------------------------------------------------------------
!
! Force explicit declarations.
!    
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Input arguments.
!    
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny ! Dimensions of grid.

  REAL, INTENT(IN) :: p(nx,ny) ! Parcel pressure (mb)
  REAL, INTENT(IN) :: t(nx,ny) ! Parcel temperature (C)
  REAL, INTENT(IN) :: td(nx,ny) ! Parcel dew point (C)

!-----------------------------------------------------------------------
!
! Output arguments.
!    
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: pc(nx,ny) ! Lifted condensation level pressure (mb)
  REAL, INTENT(OUT) :: tc(nx,ny) ! Lifted condensation level pressure (C)

!-----------------------------------------------------------------------
!
! Internal parameters.
!    
!-----------------------------------------------------------------------
  
  REAL, PARAMETER :: akap = 0.28541 ! Gas constant for dry air divided
                                    ! by specific heat at constant
                                    ! pressure for dry air.

  REAL, PARAMETER :: cta = 273.16   ! Difference between Kelvin and
                                    ! Celsius temperatures.

!-----------------------------------------------------------------------
!
! Internal variables.
!    
!-----------------------------------------------------------------------

  INTEGER :: i,j
  REAL :: c1,c2
  REAL :: rdenom

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
  
  DO j = 1,ny
    DO i = 1,nx

!-----------------------------------------------------------------------
!
!     From original routine:
!
!     Teten's formula for saturation vapor pressure as a function of
!     pressure was used in the derivation below.  For additional
!     details, see math notes by T. Schlatter dated 8 Sept 81.
!    
!-----------------------------------------------------------------------

      rdenom = 1./( (td(i,j)+237.2)*(td(i,j)+237.2) )
      c1 = 4098.026*rdenom
      c2 = 1./(akap*(t(i,j)+cta))      
      rdenom = 1./(c2-c1)
      pc(i,j) = p(i,j)*EXP(c1*c2*(t(i,j)-td(i,j))*rdenom)
      tc(i,j) = t(i,j)+c1*(t(i,j)-td(i,j))*rdenom

    END DO ! i loop
  END DO ! j loop
  RETURN
END SUBROUTINE ptlcl2d

!########################################################################
!########################################################################
!#########                                                      #########
!#########                  SUBROUTINE intrpr3d                 #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE intrpr3d(nx,ny,nz,nlev,p,var,plvl,varatp)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Interpolate variable "var" linearly in log-pressure (p).
!
!-----------------------------------------------------------------------
!
!
! AUTHOR: Keith Brewster
! April, 1995   Based on OLAPS, hence LAPS, version of same.
!
! MODIFICATION HISTORY:
! 3/11/1996  Cleaned-up, removed OLAPS artifacts.
!
! 27 June 2001, Eric Kemp
! Modified to use 3D arrays instead of 1D (column arrays).
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Input arguments
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz    ! Dimensions of grid
  INTEGER, INTENT(IN) :: nlev        ! Upper k-level for calculations.

  REAL, INTENT(IN) :: p(nx,ny,nz)    ! Pressure (mb)
  REAL, INTENT(IN) :: var(nx,ny,nz)  ! 3-D Variable to interpolate
  REAL, INTENT(IN) :: plvl(nx,ny)    ! Pressure at level to interpolate.

!-----------------------------------------------------------------------
!
! Output arguments
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: varatp(nx,ny) ! Interpolated variable.

!-----------------------------------------------------------------------
!
! Internal variables.
!
!-----------------------------------------------------------------------

  INTEGER :: i,j,k
  REAL :: w1

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  DO j = 1,ny
    DO i = 1,nx
      DO k = 2,nlev-1
        IF (p(i,j,k) < plvl(i,j)) EXIT
      END DO ! k loop
      101 CONTINUE

      w1=ALOG(p(i,j,k)/plvl(i,j))/ALOG(p(i,j,k)/p(i,j,k-1))
      varatp(i,j) = w1*var(i,j,k-1) + (1.-w1)*var(i,j,k)

    END DO ! i loop
  END DO ! j loop

  RETURN
END SUBROUTINE intrpr3d

!########################################################################
!########################################################################
!#########                                                      #########
!#########                SUBROUTINE prep_thwxn1                #########
!#########                                                      #########
!#########                     Developed by                     #########
!#########     Center for Analysis and Prediction of Storms     #########
!#########                University of Oklahoma                #########
!#########                                                      #########
!########################################################################
!########################################################################

SUBROUTINE prep_thwxn1(nx,ny,nz,pres,hgt,tk,wmr,pclhgtagl,twdf)

!-----------------------------------------------------------------------
!
! PURPOSE:
!
! Calculate maximum wet-bulb potential temperature difference in
! lowest 3 km above parcel.
!
!-----------------------------------------------------------------------
!
! AUTHOR:
!
! Eric Kemp, 28 June 2001
!
!-----------------------------------------------------------------------
!
! Force explicit declarations
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

!-----------------------------------------------------------------------
!
! Input arguments.
!
!-----------------------------------------------------------------------

  INTEGER, INTENT(IN) :: nx,ny,nz      ! Dimensions of grid
  
  REAL, INTENT(IN) :: pres(nx,ny,nz)   ! Pressure (Pa)
  REAL, INTENT(IN) :: hgt(nx,ny,nz)    ! Height (km)
  REAL, INTENT(IN) :: tk(nx,ny,nz)     ! Temperature (K)
  REAL, INTENT(IN) :: wmr(nx,ny,nz)    ! Water vapor mixing ratio (kg/kg)
  REAL, INTENT(IN) :: pclhgtagl(nx,ny) ! Parcel height (m AGL)

!-----------------------------------------------------------------------
!
! Output arguments.
!
!-----------------------------------------------------------------------

  REAL, INTENT(OUT) :: twdf(nx,ny)    ! Maximum wet-bulb potential
                                      ! temperature difference
                                      ! 3 km above parcel (C)

!-----------------------------------------------------------------------
!
! Scratch arrays.
!
!-----------------------------------------------------------------------

  REAL :: p3d(nx,ny,nz)               ! Pressure (mb)
  REAL :: t3d(nx,ny,nz)               ! Temperature (C)
  REAL :: td3d(nx,ny,nz)              ! Dew point (C)
  REAL :: hgt3d(nx,ny,nz)             ! Height (m)
  REAL :: pclhgtmsl(nx,ny)            ! Parcel height (m MSL)

!-----------------------------------------------------------------------
!
! External functions.
!
!-----------------------------------------------------------------------

  REAL, EXTERNAL :: wmr2td1

!-----------------------------------------------------------------------
!
! Other variables.
!
!-----------------------------------------------------------------------

  INTEGER :: i,j,k,n
  INTEGER :: nlevel
  REAL :: tmpwmr

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
! Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  DO k = 2,nz-1
    DO j = 1,ny
      DO i = 1, nx
        n = k-1
        p3d(i,j,n) = 0.01 * pres(i,j,k)
        hgt3d(i,j,n) = hgt(i,j,k)*1000.
        tmpwmr = 1000. * wmr(i,j,k)
        t3d(i,j,n)  = tk(i,j,k) - 273.15
        td3d(i,j,n) = wmr2td1(p3d(i,j,n),tmpwmr)
      END DO ! i loop
    END DO ! j loop
  END DO ! k loop

  nlevel = nz

  pclhgtmsl(:,:) = pclhgtagl(:,:) + hgt3d(:,:,1)

  CALL thwxn1(nx,ny,nz,nlevel,p3d,hgt,t3d,td3d,pclhgtmsl,twdf)

  RETURN
END SUBROUTINE prep_thwxn1

  FUNCTION ow(t,td,p)
!
!    g.s. stipanuk     1973          original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns the wet-bulb potential temperature ow
!   (celsius) given the temperature t (celsius), dew point td
!   (celsius), and pressure p (millibars).  the calculation for ow is
!   very similar to that for wet bulb temperature. see p.13 stipanuk (1973).
!   find the wet bulb temperature of the parcel

  atw = tw(t,td,p)

!   find the equivalent potential temperature of the parcel.

  aos= os(atw,p)

!   find the wet-bulb potential temperature.

  ow= tsa(aos,1000.)
  RETURN
  END FUNCTION ow

  FUNCTION tda(o,p)
!
!    g.s. stipanuk     1973           original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns the temperature tda (celsius) on a dry adiabat
!   at pressure p (millibars). the dry adiabat is given by
!   potential temperature o (celsius). the computation is based on
!   poisson's equation.

  ok= o+273.15
  tdak= ok*((p*.001)**.286)
  tda= tdak-273.15
  RETURN
  END FUNCTION tda

  FUNCTION oe(t,td,p)
!
!    g.s. stipanuk     1973          original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns equivalent potential temperature oe (celsius)
!   of a parcel of air given its temperature t (celsius), dew point
!   td (celsius) and pressure p (millibars).
!   find the wet bulb temperature of the parcel.

  atw = tw(t,td,p)

!   find the equivalent potential temperature.

  oe = os(atw,p)
  RETURN
  END FUNCTION oe

  FUNCTION o(t,p)
!
!    g.s. stipanuk     1973          original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns potential temperature (celsius) given
!   temperature t (celsius) and pressure p (mb) by solving the poisson
!   equation.

  tk= t+273.15
  ok= tk*((1000./p)**.286)
  o= ok-273.15
  RETURN
  END FUNCTION o

  FUNCTION w(t,p)
!
!    g.s. stipanuk     1973              original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982
!
!  this function returns the mixing ratio (grams of water vapor per
!  kilogram of dry air) given the dew point (celsius) and pressure
!  (millibars). if the temperture  is input instead of the
!  dew point, then saturation mixing ratio (same units) is returned.
!  the formula is found in most meteorological texts.

  x= esat(t)
  w= 622.*x/(p-x)
  RETURN
  END FUNCTION w

  FUNCTION esat(t)
!
!    g.s. stipanuk     1973           original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982
!
!   this function returns the saturation vapor pressure over
!   water (mb) given the temperature (celsius).
!   the algorithm is due to nordquist, w.s.,1973: "numerical approxima-
!   tions of selected meteorlolgical parameters for cloud physics prob-
!   lems," ecom-5475, atmospheric sciences laboratory, u.s. army
!   electronics command, white sands missile range, new mexico 88002.

  tk = t+273.15
  p1 = 11.344-0.0303998*tk
  p2 = 3.49149-1302.8844/tk
  c1 = 23.832241-5.02808*ALOG10(tk)
  esat = 10.**(c1-1.3816E-7*10.**p1+8.1328E-3*10.**p2-2949.076/tk)
  RETURN
  END FUNCTION esat

  FUNCTION os(t,p)
!
!    g.s. stipanuk     1973          original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns the equivalent potential temperature os
!   (celsius) for a parcel of air saturated at temperature t (celsius)
!   and pressure p (millibars).
  DATA b/2.6518986/
!   b is an empirical constant approximately equal to the latent heat
!   of vaporization for water divided by the specific heat at constant
!   pressure for dry air.

  tk = t+273.15
  osk= tk*((1000./p)**.286)*(EXP(b*w(t,p)/tk))
  os= osk-273.15
  RETURN
  END FUNCTION os

  FUNCTION tsa(os,p)
!
!    g.s. stipanuk     1973           original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns the temperature tsa (celsius) on a saturation
!   adiabat at pressure p (millibars). os is the equivalent potential
!   temperature of the parcel (celsius). sign(a,b) replaces the
!   algebraic sign of a with that of b.
!   b is an empirical constant approximately equal to 0.001 of the latent
!   heat of vaporization for water divided by the specific heat at constant
!   pressure for dry air.

  DATA b/2.6518986/
  a= os+273.15

!   tq is the first guess for tsa.

  tq= 253.15

!   d is an initial value used in the iteration below.

  d= 120.

!   iterate to obtain sufficient accuracy....see table 1, p.8
!   of stipanuk (1973) for equation used in iteration.

  DO i= 1,12
    tqk= tq-273.15
    d= d/2.
    x= a*EXP(-b*w(tqk,p)/tq)-tq*((1000./p)**.286)
    IF (ABS(x) < 1E-7) GOTO 2
    tq= tq+SIGN(d,x)
  END DO
2 tsa= tq-273.15
  RETURN
  END FUNCTION tsa

  FUNCTION tw(t,td,p)

!    g.s. stipanuk     1973           original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns the wet-bulb temperature tw (celsius)
!   given the temperature t (celsius), dew point td (celsius)
!   and pressure p (mb).  see p.13 in stipanuk (1973), referenced
!   above, for a description of the technique.
!
!
!   determine the mixing ratio line thru td and p.

  aw = w(td,p)
!
!   determine the dry adiabat thru t and p.

  ao = o(t,p)
  pi = p

!   iterate to locate pressure pi at the intersection of the two
!   curves .  pi has been set to p for the initial guess.

  DO i= 1,10
    x= .02*(tmr(aw,pi)-tda(ao,pi))
    IF (ABS(x) < 0.01) EXIT
    pi= pi*(2.**(x))
  END DO

!   find the temperature on the dry adiabat ao at pressure pi.

  ti= tda(ao,pi)

!   the intersection has been located...now, find a saturation
!   adiabat thru this point. function os returns the equivalent
!   potential temperature (c) of a parcel saturated at temperature
!   ti and pressure pi.

  aos= os(ti,pi)

!   function tsa returns the wet-bulb temperature (c) of a parcel at
!   pressure p whose equivalent potential temperature is aos.

  tw = tsa(aos,p)
  RETURN
  END FUNCTION tw

  FUNCTION tmr(w,p)
!
!    g.s. stipanuk     1973           original version.
!    reference stipanuk paper entitled:
!         "algorithms for generating a skew-t, log p
!         diagram and computing selected meteorological
!         quantities."
!         atmospheric sciences laboratory
!         u.s. army electronics command
!         white sands missile range, new mexico 88002
!         33 pages
!    baker, schlatter  17-may-1982

!   this function returns the temperature (celsius) on a mixing
!   ratio line w (g/kg) at pressure p (mb). the formula is given in
!   table 1 on page 7 of stipanuk (1973).
!
!   initialize constants

  DATA c1/.0498646455/,c2/2.4082965/,c3/7.07475/
  DATA c4/38.9114/,c5/.0915/,c6/1.2035/

  x= ALOG10(w*p/(622.+w))
  tmrk= 10.**(c1*x+c2)-c3+c4*((10.**(c5*x)-c6)**2.)
  tmr= tmrk-273.15
  RETURN
  END FUNCTION tmr

!##################################################################
!##################################################################
!######                                                      ######
!######                FUNCTION TSA_FAST                     ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

  FUNCTION tsa_fast(os,p)
!
!   THIS FUNCTION RETURNS THE TEMPERATURE TSA (CELSIUS) ON A SATURATION
!   ADIABAT AT PRESSURE P (MILLIBARS). OS IS THE EQUIVALENT POTENTIAL
!   TEMPERATURE OF THE PARCEL (CELSIUS). SIGN(A,B) REPLACES THE
!   ALGEBRAIC SIGN OF A WITH THAT OF B.
!
!    BAKER,SCHLATTER 17-MAY-1982     Original version
!    Modification for better convergence, Keith Brewster, Feb 1994.
!
!   B IS AN EMPIRICAL CONSTANT APPROXIMATELY EQUAL TO THE LATENT HEAT
!   OF VAPORIZATION FOR WATER DIVIDED BY THE SPECIFIC HEAT AT CONSTANT
!   PRESSURE FOR DRY AIR.
!
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate Convective Available Potential Energy (CAPE)
!  in each column of ARPS grid.
!
!-----------------------------------------------------------------------
!
!
!  AUTHOR: Keith Brewster
!  April, 1995   Based on OLAPS, hence LAPS, version of same.
!
!  MODIFICATION HISTORY:
!  3/11/1996  Cleaned-up, removed OLAPS artifacts.
!
!-----------------------------------------------------------------------
!
  REAL :: b
!  PARAMETER (B=2.6518986)
  PARAMETER (b=2651.8986)
  a= os+273.15
!
!   Above 200 mb figure all the moisture is wrung-out, so
!   the temperature is that which has potential temp of theta-e.
!   Otherwise iterate to find combo of moisture and temp corresponding
!   to thetae.
!
  IF( p < 200.) THEN
    tq=a*((p/1000.)**.286)
  ELSE
!   D IS AN INITIAL VALUE USED IN THE ITERATION BELOW.
    d= 120.
!   TQ IS THE FIRST GUESS FOR TSA.
    tq= 253.15
    x = 0.
!
!   ITERATE TO OBTAIN SUFFICIENT ACCURACY....SEE TABLE 1, P.8
!   OF STIPANUK (1973) FOR EQUATION USED IN ITERATION.
    DO i= 1,25
      d= 0.5*d

      x_last = x

      x= a*EXP(-b*f_mrsat(p*100.,tq)/tq)-tq*((1000./p)**.286)

      IF (ABS(x) < 1E-3) GO TO 2 
!
      IF (x_last * x < 0.) THEN
        slope = (x-x_last) / (tq - tq_last)
        delta = - x / slope
        ad = AMIN1(ABS(delta),d)
        tq_last = tq
        tq = tq + SIGN(ad,delta)
      ELSE
        tq_last = tq
        tq= tq+SIGN(d,x)
      END IF

    END DO
  END IF
2 tsa_fast = tq-273.15
  RETURN
  END FUNCTION tsa_fast

SUBROUTINE intrpr(nz,nlev,p,var,plvl,varatp)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Interpolate variable "var" linearly in log-pressure (p).
!
!-----------------------------------------------------------------------
!
!
!  AUTHOR: Keith Brewster
!  April, 1995   Based on OLAPS, hence LAPS, version of same.
!
!  MODIFICATION HISTORY:
!  3/11/1996  Cleaned-up, removed OLAPS artifacts.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE
  INTEGER :: nz,nlev
  REAL :: p(nz),var(nz)
  REAL :: plvl
  REAL :: varatp
!
  INTEGER :: k
  REAL :: w1
!
  DO k=2,nlev-1
    IF(p(k) < plvl) EXIT
  END DO
!  101 CONTINUE
!
  w1=ALOG(p(k)/plvl)/ALOG(p(k)/p(k-1))
  varatp = w1*var(k-1) + (1.-w1)*var(k)
!
  RETURN
END SUBROUTINE intrpr

  FUNCTION f_mrsat( p, t )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the saturation water vapor mixing ratio using enhanced
!  Teten's formula.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Yuhe Liu
!  01/08/1998
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    p        Pressure (Pascal)
!    t        Temperature (K)
!
!  OUTPUT:
!
!    f_mrsat  Saturation water vapor mixing ratio (kg/kg).
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_mrsat   ! Saturation water vapor mixing ratio (kg/kg)
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  REAL :: fes
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
! INCLUDE 'phycst.inc'
  REAL :: rd        ! Gas constant for dry air  (m**2/(s**2*K))
  PARAMETER( rd     = 287.0 )

  REAL :: rv        ! Gas constant for water vapor  (m**2/(s**2*K)).
  PARAMETER( rv     = 461.0 )

  REAL :: rddrv
  PARAMETER( rddrv  = rd/rv )
!-----------------------------------------------------------------------
!
!  Function f_es and inline directive for Cray PVP
!
!-----------------------------------------------------------------------
!
  REAL :: f_es

!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  fes = f_es( p,t )
  f_mrsat = rddrv * fes / (p-fes)

  RETURN
  END FUNCTION f_mrsat
!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                   FUNCTION F_ES                      ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

FUNCTION f_es( p, t )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the saturation specific humidity using enhanced Teten's
!  formula.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Yuhe Liu
!  01/08/1998
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    p        Pressure (Pascal)
!    t        Temperature (K)
!
!  OUTPUT:
!
!    f_es     Saturation water vapor pressure (Pa)
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_es      ! Saturation water vapor pressure (Pa)
!
!-----------------------------------------------------------------------
!
!  Function f_es and inline directive for Cray PVP
!
!-----------------------------------------------------------------------
!
  REAL :: f_esl, f_esi

!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  IF ( t >= 273.15 ) THEN      ! for water
    f_es = f_esl( p,t )
  ELSE                            ! for ice
    f_es = f_esi( p,t )
  END IF

  RETURN
END FUNCTION f_es

!
!-----------------------------------------------------------------------
!
!  Calculate the saturation water vapor over liquid water using
!  enhanced Teten's formula.
!
!-----------------------------------------------------------------------
!

FUNCTION f_esl( p, t )

  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_esl     ! Saturation water vapor pressure over liquid water

  REAL :: f

! INCLUDE 'globcst.inc'
  REAL :: satfwa, satfwb
  PARAMETER ( satfwa = 1.0007 )
  PARAMETER ( satfwb = 3.46E-8 )  ! for p in Pa

  REAL :: satewa, satewb, satewc
  PARAMETER ( satewa = 611.21 )   ! es in Pa
  PARAMETER ( satewb = 17.502 )
  PARAMETER ( satewc = 32.18 )
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  f = satfwa + satfwb * p
  f_esl = f * satewa * EXP( satewb*(t-273.15)/(t-satewc) )

  RETURN
END FUNCTION f_esl
!
!-----------------------------------------------------------------------
!
!  Calculate the saturation water vapor over ice using enhanced
!  Teten's formula.
!
!-----------------------------------------------------------------------
!

FUNCTION f_esi( p, t )

  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_esi     ! Saturation water vapor pressure over ice (Pa)

  REAL :: f

! INCLUDE 'globcst.inc'
  REAL :: satfia, satfib
  PARAMETER ( satfia = 1.0003 )
  PARAMETER ( satfib = 4.18E-8 )  ! for p in Pa

  REAL :: sateia, sateib, sateic
  PARAMETER ( sateia = 611.15 )   ! es in Pa
  PARAMETER ( sateib = 22.452 )
  PARAMETER ( sateic = 0.6 )
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  f = satfia + satfib * p
  f_esi = f * sateia * EXP( sateib*(t-273.15)/(t-sateic) )

  RETURN
END FUNCTION f_esi
