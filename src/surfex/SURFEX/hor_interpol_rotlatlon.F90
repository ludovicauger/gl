!     #########
SUBROUTINE HOR_INTERPOL_ROTLATLON(KLUOUT,PFIELDIN,PFIELDOUT)
!     #################################################################################
!
!!****  *HOR_INTERPOL_ROTLATLON * - Interpolation from a rotated lat/lon grid
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     U. Andrae
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2007
!!      P. Samuelsson 10/2014 Moved subroutine REGROT to separate routine
!!------------------------------------------------------------------
!
!
!
USE MODD_PREP,       ONLY : XLAT_OUT, XLON_OUT, LINTERP
USE MODD_GRID_ROTLATLON
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODI_HOR_EXTRAPOL_SURF
!
!RJ: missing modi
USE MODI_REGROT_LONLAT_ROT
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,              INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL, DIMENSION(:,:), INTENT(IN)  :: PFIELDIN  ! field to interpolate horizontally
REAL, DIMENSION(:,:), INTENT(OUT) :: PFIELDOUT ! interpolated field
!
!*      0.2    declarations of local variables
!

REAL,    ALLOCATABLE :: XLAT_IND(:),XLON_IND(:),  &
                        XRAT_OUT(:),XRON_OUT(:)

REAL,    ALLOCATABLE :: PFIELDTMP(:)

LOGICAL, ALLOCATABLE :: LMASK(:)

INTEGER :: I,J,II,JJ,IJ,IJ00,IJ01,IJ10,IJ11,INO,JL
REAL    :: WX,WY,WSUM,W00,W01,W10,W11
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOR_INTERPOL_ROTLATLON',0,ZHOOK_HANDLE)
WRITE(KLUOUT,'(A)')' | Running rotated latlon interpolation'

INO = SIZE(XLAT_OUT)

!
!*      1.    Allocations
!
ALLOCATE(XRAT_OUT(INO),       &
         XRON_OUT(INO),       &
         XLAT_IND(INO),       &
         XLON_IND(INO))

ALLOCATE(LMASK(NNI))
!
!*  Transformation of latitudes/longitudes into rotated coordinates

WRITE(KLUOUT,*)'XLAT_OUT',XLAT_OUT(10:10)
WRITE(KLUOUT,*)'XLON_OUT',XLON_OUT(10:10)

CALL REGROT_LONLAT_ROT(XLON_OUT,XLAT_OUT,   &
                       XRON_OUT,XRAT_OUT,   &
                       INO,1,INO,1,         &
                       XRLOP,XRLAP,1)  

WRITE(KLUOUT,*)'XRAT_OUT',XRAT_OUT(10:10)
WRITE(KLUOUT,*)'XRON_OUT',XRON_OUT(10:10)
WRITE(KLUOUT,*)'XRILO1,XRILA1:',XRILO1,XRILA1
WRITE(KLUOUT,*)'XRILO2,XRILA2:',XRILO2,XRILA2
WRITE(KLUOUT,*)'XRDX,XRDY:',XRDX,XRDY

DO IJ=1,INO
   XLAT_IND(IJ) = ( XRAT_OUT(IJ) - XRILA1) / XRDY + 1.
   XLON_IND(IJ) = ( XRON_OUT(IJ) - XRILO1) / XRDX + 1.
ENDDO

WRITE(KLUOUT,*)'XLAT_IND',XLAT_IND(10:10)
WRITE(KLUOUT,*)'XLON_IND',XLON_IND(10:10)

PFIELDOUT(:,:) = XUNDEF

DO JL=1,SIZE(PFIELDIN,2)

   LMASK= .TRUE.
   WHERE ( ABS(PFIELDIN(:,JL)-XUNDEF) < 1.e-6 ) LMASK = .FALSE.

   DO IJ=1,INO

      II = INT(XLON_IND(IJ))
      JJ = INT(XLAT_IND(IJ))
      IJ00 = II + NRX*(JJ - 1)
      IJ10 = IJ00 + 1
      IJ01 = IJ00 + NRX
      IJ11 = IJ01 + 1

      WX  = XLON_IND(IJ) - REAL(II)
      WY  = XLAT_IND(IJ) - REAL(JJ)
      W00 = 0.
      W01 = 0.
      W10 = 0.
      W11 = 0.
      IF (LMASK(IJ00)) W00 = (1.-WX)*(1.-WY)
      IF (LMASK(IJ01)) W01 = (1.-WX)*    WY
      IF (LMASK(IJ10)) W10 =     WX *(1.-WY)
      IF (LMASK(IJ11)) W11 =     WX *    WY

      WSUM = W00 + W01 + W10 + W11

      IF ( ABS(WSUM) < 1.e-6 ) CYCLE

      !
      ! Bi linear
      !
      PFIELDOUT(IJ,JL) = ( W00*PFIELDIN(IJ00,JL) +       &
                           W01*PFIELDIN(IJ01,JL) +       &
                           W10*PFIELDIN(IJ10,JL) +       &
                           W11*PFIELDIN(IJ11,JL) )/WSUM  

   ENDDO
ENDDO

!
!*      5.    Extrapolations if some points were not interpolated
!

WRITE(KLUOUT,*) ' Remaining horizontal extrapolations, if any'

ALLOCATE(PFIELDTMP(INO))

DO JL=1,SIZE(PFIELDOUT,2)

   !* no missing point
   IF (COUNT(PFIELDOUT(:,JL)==XUNDEF .AND. LINTERP(:))==0) CYCLE

   !* no data point
   IF (COUNT(PFIELDOUT(:,JL)/=XUNDEF)==0) CYCLE

   WRITE(KLUOUT,*) ' Total number of valid data     : ',COUNT(PFIELDOUT(:,JL)/=XUNDEF)
   WRITE(KLUOUT,*) ' Number of points to extrapolate: ',COUNT(PFIELDOUT(:,JL)==XUNDEF .AND. LINTERP(:))

   PFIELDTMP(:) = PFIELDOUT(:,JL)

   CALL HOR_EXTRAPOL_SURF(KLUOUT,'LALO',                     &
                          XLAT_OUT,XLON_OUT,PFIELDTMP,       &
                          XLAT_OUT,XLON_OUT,PFIELDOUT(:,JL),LINTERP)

ENDDO

!
!*      6.    Deallocations
!
DEALLOCATE(XRAT_OUT,XRON_OUT,    &
           XLAT_IND,XLON_IND,    &
           LMASK,PFIELDTMP)  
!
IF (LHOOK) CALL DR_HOOK('HOR_INTERPOL_ROTLATLON',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------------
END SUBROUTINE HOR_INTERPOL_ROTLATLON
