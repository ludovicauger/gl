SUBROUTINE CCN(NLON,NLAT,LON,LAT,ZCCN)
!-----------------------------------------------------------------------
!
! Purpose:
! calculate cloud particle concentration
! Method:
! particle concentration: Based on prevoius radiation and condesation code in
! Hirlam, Liu-Penner 2007 ( journal of climate, p 4526-47)
!
! Author: Karl-Ivar Ivarsson
!
!-----------------------------------------------------------------------
!     variable        type         content
!     ========        ====         =======
!
!     INPUT  arguments  (arguments d'entree)
!----------------------------------------------
!     nlon      : number of e-w grid points 
!     nlat      : number of n-s grid points 
!     lat       : latitude in degrees
!     lon       : longitude in degrees
!
!     OUTPUT  arguments  (arguments d'sortie)
!---------------------------------------------
!     zccn      : Number of cloud cond. nuclies ( cm-3) 
!
!     ==================================================================
!     1. Declarations.
!     ==================================================================
!     1.1 MODULES USED
!-----------------------------------------------------------------------

  USE glkind,           ONLY: jpim,jprb
!
!     1.2 ARGUMENT DECLARATIONS
!     ----------------------------------------------------
!  Input Arguments
!
  IMPLICIT NONE

  INTEGER(KIND=JPIM),  INTENT(IN)           ::   NLON, NLAT

  REAL(KIND=JPRB)   ,  INTENT(IN)           ::  LAT(NLON,NLAT)
  REAL(KIND=JPRB)   ,  INTENT(IN)           ::  LON(NLON,NLAT)

!  Output Arguments
  
  REAL(KIND=JPRB)   ,  INTENT(OUT)          ::  ZCCN(NLON,NLAT)

!  1.3  OTHER DECLARATIONS
!  -------------------------

! work variables

  INTEGER(KIND=JPIM) ::  ix, jy

  REAL(KIND=JPRB) :: ZLAT,ZLON,ZXX,ZYY,ZWGT

  REAL(KIND=JPRB) :: ZMAX    ! value of geographical
  REAL(KIND=JPRB) :: ZMIN    ! d:o min


  ZMAX = 400._JPRB
  ZMIN = 100._JPRB

  DO jy = 1,NLAT

     DO ix = 1,NLON

        ZLAT = LAT(ix,jy)
        ZLON = LON(ix,jy)

        IF(ZLON > 15._JPRB )THEN

           IF(ZLAT > 50._JPRB )THEN
              ZYY = SQRT( 0.1_JPRB*(ZLON-15._JPRB)**2  + &
                   (ZLAT - 50._JPRB)**2)*110._JPRB
           ELSE
              ZYY = SQRT(0.1_JPRB*(ZLON -15._JPRB)**2 + &
                   0.3_JPRB*(ZLAT - 50._JPRB)**2)*110._JPRB
           ENDIF

        ELSE

           IF(ZLAT > 50 )THEN
              ZYY = SQRT(0.75_JPRB*(ZLON-15._JPRB)**2 + &
                   (ZLAT - 50._JPRB)**2)*110._JPRB
           ELSE
              ZYY = SQRT(0.75_JPRB*(ZLON-15._JPRB)**2 + &
                   0.3_JPRB*(ZLAT - 50._JPRB)**2)*110._JPRB
           ENDIF

        ENDIF

   !        Distance in km from cleanest point :

        ZXX = (90._JPRB-ZLAT)*110._JPRB

        ZXX = MIN(3000._JPRB,ZXX)
        ZYY = MIN(3000._JPRB,ZYY)

        ZWGT = MAX(0._JPRB,0.5_JPRB + (ZXX - ZYY)/6000._JPRB)
        ZWGT = ZWGT**3


        ZCCN(ix,jy) = ZWGT*ZMAX + (1.-ZWGT)*ZMIN

     ENDDO

  ENDDO
  
END SUBROUTINE CCN
