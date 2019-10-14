<<<<<<< HEAD
SUBROUTINE SUEFPG3(YDEGEO,YDDIM,YDEDIM,KGP,PLA,PLO,KGP_DEP,PLA_DEP,PLO_DEP,LDMASK,KFPWIDE)
=======
SUBROUTINE SUEFPG3(KFPBOYD,KFPDOM,YDFPUSERGEO,YDGEOMETRY,KGP,KGP_DEP,LDWIDER,PLA_DEP,PLO_DEP,LDMASK)
>>>>>>> mf-CY46T1_bf.02

!**** *SUEFPG3*  - INITIALIZE OUTPUT GEOMETRY (Full-POS) - special things for Aladin

!     PURPOSE.
!     --------
!        To select the output points that are inside the domain of the model

!**   INTERFACE.
!     ----------
!       *CALL* *SUEFPG3*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT :
!         KFPBOYD          : use Boyd biperiodicization or not (0)
!         KFPDOM           : number of subdomains
!         YDFPUSERGEO      : post-processing geometries
!         YDGEOMETRY       : model geometry
!         KGP              : number of points on the complete output grid(s)
!         KGP_DEP          : number of points on the complete interpolation grid(s)
!         LDWIDER : .TRUE. if the output domain is allowed to be larger than the input one
!         PLA_DEP, PLO_DEP : latitudes, longitudes of the interpolation grid 

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     ABOR1

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      Original : 98-10-01 from sufpg.F

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      JD. Gril 24-Nov-2004 Modifs for Mercator Rotated Tilted
!      R. El Khatib 25-Jul-2012 Prune bogussing
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 27-Jul-2016 interpolations over C+I+E ; recode LDWIDER
!      R. El Khatib 16-Jan-2016 mask I+E zone if LDWIDER  
!      I. Etchevers 29-Sep-2017 Post-Processing in I-zone for FRANGP0025
!     ------------------------------------------------------------------

<<<<<<< HEAD
USE YOMDIM   , ONLY : TDIM
USE YEMDIM   , ONLY : TEDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRB, JPRD
>>>>>>> mf-CY46T1_bf.02
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARFPOS  , ONLY : JPROW
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRPLANE
USE YOMCST   , ONLY : RPI      ,RA
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,XY_STD_TO_NEW_ORIGIN,LATLON_TO_XY,&
                    & XY_TO_LATLON,ANGLE_DOMAIN,REF_DATAS,XY_NEW_TO_STD_ORIGIN
<<<<<<< HEAD
USE YOMFPC   , ONLY : LWIDER_DOM, NFPBOYD, CFPFMT
USE YOMFPD   , ONLY : NFPLUX, NFPGUX, NLON, NLAT, NFPRLX, NFPRLY, NFPRUX, NFPRUY
=======
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE GEOMETRY_MOD , ONLY : GEOMETRY
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------

IMPLICIT NONE

<<<<<<< HEAD
TYPE(TEGEO), INTENT(INOUT) :: YDEGEO
TYPE(TDIM) , INTENT(INOUT) :: YDDIM
TYPE(TEDIM), INTENT(IN) :: YDEDIM
=======
INTEGER(KIND=JPIM),INTENT(IN) :: KFPBOYD
INTEGER(KIND=JPIM),INTENT(IN) :: KFPDOM
TYPE (TFPUSERGEO), INTENT(IN) :: YDFPUSERGEO(KFPDOM)
TYPE(GEOMETRY),    INTENT(IN) :: YDGEOMETRY
>>>>>>> mf-CY46T1_bf.02
INTEGER(KIND=JPIM),INTENT(IN) :: KGP 
INTEGER(KIND=JPIM),INTENT(IN) :: KGP_DEP 
LOGICAL,           INTENT(IN) :: LDWIDER
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLA_DEP(KGP_DEP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLO_DEP(KGP_DEP)
LOGICAL           ,INTENT(OUT)   :: LDMASK(KGP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ICOUNT ! counted number of output points inside the model area
INTEGER(KIND=JPIM) :: ICOUNT_C, ICOUNT_E ! number of output points if C+I, E outside input model area

INTEGER(KIND=JPIM) :: IERR, IERRMAX, INUM, J, JI, ILON, ILAT

REAL(KIND=JPRB) :: ZDIF1, ZDIF2, ZEGG, ZXMAX, ZXMIN, ZYMAX, ZYMIN, ZEPS
REAL(KIND=JPRB) :: ZXMAX2, ZXMIN2, ZYMAX2, ZYMIN2
REAL(KIND=JPRB) :: ZXMAXSAFE, ZXMINSAFE, ZYMAXSAFE, ZYMINSAFE
INTEGER(KIND=JPIM) ::  IROWX, IROWY
<<<<<<< HEAD
REAL(KIND=JPRB) :: ZLOMAX, ZLOMIN, ZLAMAX, ZLAMIN
=======
INTEGER(KIND=JPIM) :: IPTR, IPTR_DEP , JDOM, IBWXO, IBWYO, JLON, ILONF, JGL, ILATF, IND1, IND
>>>>>>> mf-CY46T1_bf.02

TYPE (LOLA)                :: YL_TLKRES, YL_TLREFC, YL_NWORIG
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: YL_TLGRID_XY(:), YL_TLGRID_XY1(:)

REAL(KIND=JPRB):: ZFPLA(KGP), ZFPLO(KGP) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEFPG3',0,ZHOOK_HANDLE)
ASSOCIATE(NFPLUX=>YDFPUSERGEO%NFPLUX, NFPGUX=>YDFPUSERGEO%NFPGUX, NLON=>YDFPUSERGEO%NLON, &
 & NFPSIZEG=>YDFPUSERGEO%NFPSIZEG, NFPSIZEG_DEP=>YDFPUSERGEO%NFPSIZEG_DEP, CFPGRID=>YDFPUSERGEO%CFPGRID, &
 & NFPBWX=>YDFPUSERGEO%NFPBWX, NFPBWY=>YDFPUSERGEO%NFPBWY, NLAT=>YDFPUSERGEO%NLAT, &
 & NFPRLX=>YDFPUSERGEO%NFPRLX, NFPRLY=>YDFPUSERGEO%NFPRLY, NFPRUX=>YDFPUSERGEO%NFPRUX, NFPRUY=>YDFPUSERGEO%NFPRUY, &
 & YDEGEO=>YDGEOMETRY%YREGEO, YDDIM=>YDGEOMETRY%YRDIM, YDEDIM=>YDGEOMETRY%YREDIM)
ASSOCIATE(ELON1=>YDEGEO%ELON1, ELON0=>YDEGEO%ELON0, ELATC=>YDEGEO%ELATC, LMRT=>YDEGEO%LMRT,  &
 & ELAT1=>YDEGEO%ELAT1, ELAT0=>YDEGEO%ELAT0, ELONC=>YDEGEO%ELONC, EDELY=>YDEGEO%EDELY, EDELX=>YDEGEO%EDELX, &
 & NBZONL=>YDEDIM%NBZONL, NBZONG=>YDEDIM%NBZONG, NDGUXG=>YDDIM%NDGUXG, NDLUXG=>YDDIM%NDLUXG)


! Limits of coordinates in C+I of the input model :
ZXMIN=0._JPRB
ZYMIN=0._JPRB
ZXMAX=REAL(NDLUXG,JPRB)*EDELX
ZYMAX=REAL(NDGUXG,JPRB)*EDELY

! The former code was such :
ZXMIN2=REAL(JPROW-1,JPRB)*EDELX
ZYMIN2=REAL(JPROW-1,JPRB)*EDELY
ZXMAX2=REAL(NDLUXG-JPROW,JPRB)*EDELX
ZYMAX2=REAL(NDGUXG-JPROW,JPRB)*EDELY

! Limits of coordinates in C (including a security of width JPROW) of the input model :
IROWX=YDEDIM%NBZONL+JPROW
IROWY=YDEDIM%NBZONG+JPROW
<<<<<<< HEAD
ZXMINSAFE=REAL(IROWX-NFPRLX,JPRB)*EDELX
ZYMINSAFE=REAL(IROWY-NFPRLY,JPRB)*EDELY
ZXMAXSAFE=REAL(NDLUXG-IROWX+NFPRUX,JPRB)*EDELX
ZYMAXSAFE=REAL(NDGUXG-IROWY+NFPRUY,JPRB)*EDELY
=======
ZXMINSAFE=REAL(IROWX-NFPRLX(1),JPRB)*EDELX
ZYMINSAFE=REAL(IROWY-NFPRLY(1),JPRB)*EDELY
ZXMAXSAFE=REAL(NDLUXG-IROWX+NFPRUX(1),JPRB)*EDELX
ZYMAXSAFE=REAL(NDGUXG-IROWY+NFPRUY(1),JPRB)*EDELY


!     0. POINTS OVER C+I+E
!        -----------------

IPTR=0
IPTR_DEP=0
DO JDOM=1,KFPDOM
  IF (KFPBOYD == 0) THEN
    ZFPLA(IPTR+1:IPTR+NFPSIZEG(JDOM))=PLA_DEP(IPTR_DEP+1:IPTR_DEP+NFPSIZEG_DEP(JDOM))
    ZFPLO(IPTR+1:IPTR+NFPSIZEG(JDOM))=PLO_DEP(IPTR_DEP+1:IPTR_DEP+NFPSIZEG_DEP(JDOM))
  ELSE
  ! Fill C+I+E from C+I+W
    IBWXO=NFPBWX(JDOM)+NLON(JDOM)-NFPLUX(JDOM)
    IBWYO=NFPBWY(JDOM)+NLAT(JDOM)-NFPGUX(JDOM)
    DO JLON=1+IBWXO,NLON(JDOM)+IBWXO
      ILONF=MODULO(JLON-1-NFPBWX(JDOM)-(NLON(JDOM)-NFPLUX(JDOM)),NLON(JDOM))+1
      DO JGL=1+IBWYO,NLAT(JDOM)+IBWYO
        ILATF=MODULO(JGL-1-NFPBWY(JDOM)-(NLAT(JDOM)-NFPGUX(JDOM)),NLAT(JDOM))+1
        IND1=(NFPLUX(JDOM)+2*NFPBWX(JDOM)+2*(NLON(JDOM)-NFPLUX(JDOM)))*(JGL-1)+JLON
        IND=NLON(JDOM)*(ILATF-1)+ILONF
        ZFPLA(IPTR+IND)=PLA_DEP(IPTR_DEP+IND1)
        ZFPLO(IPTR+IND)=PLO_DEP(IPTR_DEP+IND1)
      ENDDO
    ENDDO
  ENDIF
  IPTR=IPTR+NFPSIZEG(JDOM)
  IPTR_DEP=IPTR_DEP+NFPSIZEG_DEP(JDOM)
ENDDO
>>>>>>> mf-CY46T1_bf.02

!     1. SELECT POINTS
!        -------------

! Output point should remain inside the input model domain :
ICOUNT=0
IF (CFPGRID(1)=='LALON') THEN
  ! Because of ngptot_cap, use JPROW for security to ensure no point of
  ! the model E-zone in Y direction will be used
<<<<<<< HEAD
  IF (.NOT.LWIDER_DOM) THEN
    DO JI=1, KGP
      IF (PLA(JI)<ZYMIN2 .OR. PLA(JI)>ZYMAX2 .OR. PLO(JI)<ZXMIN .OR. PLO(JI)>ZXMAX) THEN
=======
  IF (.NOT.LDWIDER) THEN
    DO JI=1, KGP
      IF (ZFPLA(JI)<ZYMIN2 .OR. ZFPLA(JI)>ZYMAX2 .OR. ZFPLO(JI)<ZXMIN .OR. ZFPLO(JI)>ZXMAX) THEN  
>>>>>>> mf-CY46T1_bf.02
        LDMASK(JI)=.FALSE.
      ELSE
        LDMASK(JI)=.TRUE.
        ICOUNT=ICOUNT+1
      ENDIF
    ENDDO
  ELSE
    ! If wider domain then select area C only, not C+I => secure with JPROW to be sure not to pick points over I
    DO JI=1, KGP
<<<<<<< HEAD
      IF (PLA(JI)<ZYMINSAFE .OR. PLA(JI)>ZYMAXSAFE .OR. PLO(JI)<ZXMINSAFE .OR. PLO(JI)>ZXMAXSAFE) THEN
=======
      IF (ZFPLA(JI)<ZYMINSAFE .OR. ZFPLA(JI)>ZYMAXSAFE .OR. ZFPLO(JI)<ZXMINSAFE .OR. ZFPLO(JI)>ZXMAXSAFE) THEN  
>>>>>>> mf-CY46T1_bf.02
        LDMASK(JI)=.FALSE.
      ELSE
        LDMASK(JI)=.TRUE.
        ICOUNT=ICOUNT+1
      ENDIF
    ENDDO
  ENDIF
ELSE

! test C+I for Boyd
! test C+I+E for Spline because E should have been virtually located inside the input model domain
!DEC$ IVDEP
  DO JI=1, KGP
    ILAT=(JI-1)/NLON(1)+1
    ILON=JI-(ILAT-1)*NLON(1)
    IF ( (KFPBOYD ==0 .OR.(ILAT <= NFPLUX(1) .AND. ILON <= NFPGUX(1))) .AND. &
      & (ZFPLA(JI)<ZYMIN .OR. ZFPLA(JI)>ZYMAX .OR. ZFPLO(JI)<ZXMIN .OR. ZFPLO(JI)>ZXMAX)) THEN  
      LDMASK(JI)=.FALSE.
    ELSE
      LDMASK(JI)=.TRUE.
      ICOUNT=ICOUNT+1
    ENDIF
  ENDDO
ENDIF
IF (ICOUNT /= KGP) THEN
  IF (LDWIDER) THEN
    ! Recompute the location of points outside the domain to put them inside,
    ! except for Boyd + actual extension zone which needs a larger area anyway
    IF (CFPGRID(1)=='LALON') THEN
      ! Because of ngptot_cap, use JPROW for security to ensure no point of
      ! the model E-zone in Y direction will be used
      DO JI=1, KGP
        IF (.NOT.LDMASK(JI)) THEN
<<<<<<< HEAD
          PLA(JI)=MAX(MIN(PLA(JI),ZYMAXSAFE),ZYMINSAFE)
          PLA_DEP(JI)=PLA(JI)
          PLO(JI)=MAX(MIN(PLO(JI),ZXMAXSAFE),ZXMINSAFE)
          PLO_DEP(JI)=PLO(JI)
=======
          ZFPLA(JI)=MAX(MIN(ZFPLA(JI),ZYMAXSAFE),ZYMINSAFE)
          PLA_DEP(JI)=ZFPLA(JI)
          ZFPLO(JI)=MAX(MIN(ZFPLO(JI),ZXMAXSAFE),ZXMINSAFE)
          PLO_DEP(JI)=ZFPLO(JI)
>>>>>>> mf-CY46T1_bf.02
        ENDIF
      ENDDO
      WRITE(NULOUT,*) 'SUEFPG3 NOTICE : THE OUTPUT POINTS OUTSIDE THE INPUT MODEL DOMAIN HAVE BEEN MOVED TO THE BORDERS'
    ELSEIF (KFPBOYD ==0 .OR. (NFPLUX(1) == NLON(1) .AND. NFPGUX(1) == NLAT(1)) ) THEN
      DO JI=1, KGP
        IF (.NOT.LDMASK(JI)) THEN
          ZFPLA(JI)=MAX(MIN(ZFPLA(JI),ZYMAX),ZYMIN)
          PLA_DEP(JI)=ZFPLA(JI)
          ZFPLO(JI)=MAX(MIN(ZFPLO(JI),ZXMAX),ZXMIN)
          PLO_DEP(JI)=ZFPLO(JI)
        ENDIF
      ENDDO
      WRITE(NULOUT,*) 'SUEFPG3 NOTICE : THE OUTPUT POINTS OUTSIDE THE INPUT MODEL DOMAIN HAVE BEEN MOVED TO THE BORDERS'
    ELSE
      WRITE(NULOUT,*) 'SUEFPG3 WARNING: THE OUTPUT DOMAIN IS LARGER THAN THE INPUT MODEL DOMAIN'
    ENDIF
  ELSE
    ! There are points outside the model area
    WRITE(NULOUT,*) ' X MIN = ', ZXMIN, ' X MAX = ', ZXMAX
    WRITE(NULOUT,*) ' Y MIN = ', ZYMIN, ' Y MAX = ', ZYMAX
    INUM=1
    IERRMAX=10
    DO JI=1, KGP
      IF (.NOT.LDMASK(JI)) THEN
        WRITE(NULOUT,*) ' INDEX, X, Y = ', JI,ZFPLO(JI),ZFPLA(JI)
        INUM=INUM+1
        IF (INUM > IERRMAX) THEN
          WRITE(NULOUT,*) '  ETC ...'
          EXIT
        ENDIF
      ENDIF
    ENDDO
    IF (KFPBOYD ==0 .AND. (NFPLUX(1) /= NLON(1) .AND. NFPGUX(1) /= NLAT(1))) THEN
      ICOUNT_C=0
      ICOUNT_E=0
      DO JI=1, KGP
        IF (ZFPLA(JI)<ZYMIN .OR. ZFPLA(JI)>ZYMAX .OR. ZFPLO(JI)<ZXMIN .OR. ZFPLO(JI)>ZXMAX) THEN
          ILAT=(JI-1)/NLON(1)+1
          ILON=JI-(ILAT-1)*NLON(1)
          IF  (ILAT <= NFPLUX(1) .AND. ILON <= NFPGUX(1)) THEN  
            ICOUNT_C=ICOUNT_C+1
          ELSE
            ICOUNT_E=ICOUNT_E+1
          ENDIF
        ENDIF
      ENDDO
      IF (ICOUNT_C > 0) THEN
        WRITE(NULOUT,*) 'SUEFPG3 : OUTPUT POINTS HAVE BEEN DETECTED OUTSIDE THE INPUT MODEL DOMAIN'
      ELSEIF (ICOUNT_E > 0) THEN
        WRITE(NULOUT,*) 'SUEFPG3 ERROR : VIRTUAL EXTENSION ZONE STILL OUTSIDE THE INPUT MODEL DOMAIN'
        WRITE(NULOUT,*) 'TRY TO INCREASE RCO_EZO IN NAMELIST'
      ENDIF
    ELSE
      WRITE(NULOUT,*) 'SUEFPG3 : OUTPUT POINTS HAVE BEEN DETECTED OUTSIDE THE INPUT MODEL DOMAIN'
    ENDIF
    CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
  ENDIF
ENDIF

!     3. TEST THE REVERSIBILITY BETWEEN XY_TO_LATLON AND LATLON_TO_XY
!        ------------------------------------------------------------

!  The case .NOT.LRPLANE is not tested since the transformation
!  is trivial (like in LMAP=.F.). In fact, the geometric routines cannot
!  be used in LRPLANE=.F. at all.

IF (LRPLANE) THEN
  ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
  IF (LMRT .AND. (ABS(ELAT0) >= ZEPS)) THEN
    WRITE(NULOUT,*) 'SUEFPG3: ELAT0=',ELAT0,&
    & ' MUST BE EQUAL ZERO IF LMRT IS TRUE!'
    CALL ABOR1('SUEFPG3: LMRT & ELAT0 INCONSISTENT')
  ENDIF 
  YL_TLKRES%LON=(ELON0*180._JPRB)/RPI
  YL_TLKRES%LAT=(ELAT0*180._JPRB)/RPI
  YL_TLKRES=ANGLE_DOMAIN(YL_TLKRES,RPI,'+-','D')
  YL_NWORIG%LON=(ELON1*180._JPRB)/RPI
  YL_NWORIG%LAT=(ELAT1*180._JPRB)/RPI
  YL_NWORIG=ANGLE_DOMAIN(YL_NWORIG,RPI,'+-','D')
  YL_TLREFC%LON=(ELONC*180._JPRB)/RPI
  YL_TLREFC%LAT=(ELATC*180._JPRB)/RPI
  YL_TLREFC=ANGLE_DOMAIN(YL_TLREFC,RPI,'+-','D')
  YL_TLMODDOM=REF_DATAS(YL_TLKRES,RA,YL_TLREFC,LMRT)
  ALLOCATE(YL_TLGRID_XY(KGP))
  ALLOCATE(YL_TLGRID_XY1(KGP))
  YL_TLGRID_XY(1:KGP)%X=ZFPLO(1:KGP)
  YL_TLGRID_XY(1:KGP)%Y=ZFPLA(1:KGP)

! translate TLGRID_XY to the system with the standard origin from the
! current system with the origin at [ELON1,ELAT1] (by XY_NEW_TO_STD_ORIGIN)
! then calculate lat-lon coordinates (by XY_TO_LATLON)
! then calculate back x-y coordinates with the standard origin (LATLON_TO_XY)
! and then move it back to the system with the origin at [ELON1,ELAT1]
!                                                   (by XY_STD_TO_NEW_ORIGIN)
  YL_TLGRID_XY1=XY_STD_TO_NEW_ORIGIN(&
   & YL_NWORIG,&
   & LATLON_TO_XY     (&
   & XY_TO_LATLON   (&
   & XY_NEW_TO_STD_ORIGIN(&
   & YL_NWORIG,&
   & YL_TLGRID_XY,&
   & YL_TLMODDOM,RPI     ),&
   & YL_TLMODDOM,RPI),&
   & YL_TLMODDOM,RPI),&
   & YL_TLMODDOM,RPI   )   

  IF (JPRD==JPRB) THEN
    ZEGG=1.E-8_JPRB    ! large tolerance  for EGGN !!
  ELSE
    ZEGG=1.5E-1_JPRB    ! large tolerance  for EGGN !!
  ENDIF
  IERR=0
  DO J=1,KGP
    ZDIF1 = ABS(YL_TLGRID_XY1(J)%X-ZFPLO(J))
    ZDIF2 = ABS(YL_TLGRID_XY1(J)%Y-ZFPLA(J))
    IF (ZDIF1 > ZEGG.OR.ZDIF2 > ZEGG) THEN
      WRITE(NULOUT,'('' GRID POINT                  >> '',I12,''  : X, Y = '',F21.10,F21.10)') J, ZFPLO(J),ZFPLA(J)
      WRITE(NULOUT,'('' TO_XY(TO_LATLON(GRID POINT))>> '',I12,''  : X, Y = '',F21.10,F21.10)') J, YL_TLGRID_XY1(J)%X,YL_TLGRID_XY1(J)%Y
      IERR=IERR+1
    ENDIF
  ENDDO
  ZDIF1=0._JPRB
  DO J=1,KGP
    ZDIF1=ZDIF1+(YL_TLGRID_XY1(J)%X-ZFPLO(J))**2 +(YL_TLGRID_XY1(J)%Y-ZFPLA(J))**2
  ENDDO
  ZDIF2=SQRT(ZDIF1/REAL(2*KGP,KIND=JPRB))
  WRITE(NULOUT,'('' ROOT MEAN SQUARE OF THE ERROR OF REVERSIBILITY OF XY_TO_LATLON AND LATLON_TO_XY >> '',F21.10)') ZDIF2
  DEALLOCATE(YL_TLGRID_XY)
  DEALLOCATE(YL_TLGRID_XY1)
ENDIF
! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEFPG3',1,ZHOOK_HANDLE)
END SUBROUTINE SUEFPG3


