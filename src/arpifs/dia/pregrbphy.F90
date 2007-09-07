SUBROUTINE PREGRBPHY(KGRIBCD,KLEV,CDREPR,CDLTYPE,&
 & KSEC0,KSEC1,KSEC2,KSEC3,KSEC4)

!**** *PREGRBPHY*  - Modify GRIB headers

!     Purpose.  To modify the GRIB headers before calling GRIBEX .
!     --------    in physics dimension fields (coarse physics setup)

!**   Interface.
!     ----------
!        *CALL* *PREGRBPHY(...)

!        Explicit arguments :   KGRIBCD - GRIB code             (input)
!        --------------------   KLEV    - level                 (input)
!                               CDREPR  - representation type   (input)
!                               CDLTYPE - level type            (input)

!        Implicit arguments :  Common YOM_PHYS_GRID
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  none 
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mariano Hortal  *ECMWF* after PREGRBENC

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RPI, RDAY
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMCT0   , ONLY :   CTYPE    ,NCONF    ,LOBSC1   ,NSTEPINI,LFPOS
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NDGLG
!!$USE YOMDPHY  , ONLY : NCSS
!!$USE YOMPHYDS , ONLY : NSOILBGB
USE YOMDYN   , ONLY : TSTEP
USE YOMGRB   , ONLY : MSEC0,  MSEC1,    MSEC3,  MSEC4    ,&
 & NSTEPLPP , &
 & NLOCGRB  ,NTOTENS  ,&
 & NGRBMX2T ,NGRBMN2T ,NGRBCLWC ,NGRBCIWC ,&
 & NGRBCC   ,NGRBSD   ,NGRBFSR  ,NGRB10FG 
USE YOMVAR   , ONLY : NUPTRA, MUPTRA, NSIM4D, LTWINC
USE YOMFPD   , ONLY : NLAT
USE YOMFPG   , ONLY : NFPRGRI  ,NFPHTYP
USE YOMGEM   , ONLY : NLOENG
USE YOMCOAPHY   , ONLY : NPHYINT
USE YOM_PHYS_GRID , ONLY : PHYS_GRID

IMPLICIT NONE

INTERFACE
#include "surf_inq.h"
END INTERFACE

#include "abor1.intfb.h"
#include "fcttim.h"

!     DUMMY ARGUMENTS
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBCD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
CHARACTER         ,INTENT(IN)    :: CDREPR*(*) 
CHARACTER         ,INTENT(IN)    :: CDLTYPE*(*) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSEC0(:) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSEC1(:) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSEC2(:) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSEC3(:) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSEC4(:) 
! === END OF INTERFACE BLOCK ===

!     EXTERNAL INTEGER FUNCTIONS
INTEGER(KIND=JPIM), EXTERNAL :: ISRCHEQ

INTEGER(KIND=JPIM) :: IDAY, IDAYLPP, IHOUR,&
 & IHOURLPP, ILSI, ILSQ, ILST, IPTS, ISEC, ISECLPP, &
 & ISTEPLPP, JGL,ILATS,IDGLG, &
 & ISEC0, IHOUR0
INTEGER(KIND=JPIM) :: ISHOUR, IHDAY

REAL(KIND=JPRB) :: ZBOT, ZTOP
!!$REAL(KIND=JPRB) :: ZRDAT(NCSS),ZRDAW(NCSS)

LOGICAL :: LLFPOSRES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

  CALL ABOR1(' PREGRBPHY IS DEAD /MH')
!!$IF (LHOOK) CALL DR_HOOK('PREGRBPHY',0,ZHOOK_HANDLE)
!!$CALL GSTATS(1718,0)

!!$IF(NPHYINT /= 1 .AND. NPHYINT /= 2) THEN
!!$  WRITE(NULERR,*) ' NPHYINT=',NPHYINT,' invalid for PREGRBPHY'
!!$  CALL ABOR1(' NPHYINT invalid for PREGRBPHY')
!!$ENDIF
!!$
!!$IF(.NOT.LFPOS) THEN
!!$  WRITE(NULERR,*) ' PREGRBPHY, LFPOS=.F.'
!!$  CALL ABOR1(' PREGRBPHY, LFPOS=.F.')
!!$ENDIF
!!$
!!$ISHOUR=3600
!!$IHDAY=24
!!$
!!$CALL SURF_INQ(PRDAT=ZRDAT,PRDAW=ZRDAW)
!!$
!!$IF(SIZE(KSEC0) < SIZE(MSEC0)) CALL ABOR1('PREGRBPHY:KSEC0 TOO SMALL!')
!!$KSEC0(:) = MSEC0(:)
!!$IF(SIZE(KSEC1) < SIZE(MSEC1)) CALL ABOR1('PREGRBPHY:KSEC1 TOO SMALL!')
!!$KSEC1(:) = MSEC1(:)
!!$IF(SIZE(KSEC2) < 22+PHYS_GRID%NDGLG) THEN
!!$  WRITE(NULERR,*) ' PREGRBPHY, CDREPR=',CDREPR,' SIZE(KSEC2)=',SIZE(KSEC2),&
!!$    &' 22+KDGLG=',22+PHYS_GRID%NDGLG
!!$  CALL ABOR1('PREGRBPHY:KSEC2 TOO SMALL!')
!!$ENDIF
!!$
!!$KSEC2(1) = 4
!!$KSEC2(3) = PHYS_GRID%NDGLG
!!$KSEC2(4) = 180._JPRB/RPI*1000._JPRB*ASIN(PHYS_GRID%RMU(1))
!!$KSEC2(5) = 0
!!$KSEC2(6) = 0
!!$KSEC2(7) = 180._JPRB/RPI*1000._JPRB*ASIN(PHYS_GRID%RMU(PHYS_GRID%NDGLG))
!!$KSEC2(8) = (360*1000*(PHYS_GRID%NLOENG(1)-1))/PHYS_GRID%NLOENG(1)
!!$KSEC2(9) = 360*1000/PHYS_GRID%NLOENG(1)
!!$KSEC2(10) = (PHYS_GRID%NDGLG+1)/2
!!$KSEC2(11) = 0
!!$KSEC2(12) = 0
!!$KSEC2(13) = 0
!!$KSEC2(14) = 0
!!$KSEC2(15) = 0
!!$KSEC2(16) = 0
!!$KSEC2(17)=MIN(NFPHTYP,1)
!!$KSEC2(18) = 0
!!$KSEC2(19) = 0
!!$KSEC2(20) = 0
!!$KSEC2(21) = 0
!!$KSEC2(22) = 0
!!$IF(KSEC2(17) == 1) THEN
!!$  DO JGL=1,PHYS_GRID%NDGLG
!!$    KSEC2(22+JGL) = PHYS_GRID%NLOENG(JGL)
!!$  ENDDO
!!$ELSE
!!$  KSEC2(2) = PHYS_GRID%NDLON
!!$ENDIF
!!$
!!$IF(SIZE(KSEC3) < SIZE(MSEC3)) CALL ABOR1('PREGRBPHY:KSEC3 TOO SMALL!')
!!$KSEC3(:) = MSEC3(:)
!!$IF(SIZE(KSEC4) < SIZE(MSEC4)) CALL ABOR1('PREGRBPHY:KSEC4 TOO SMALL!')
!!$KSEC4(:) = MSEC4(:)
!!$
!!$!*       2.    PREPARE GRIBHEADERS
!!$!              -------------------
!!$ISEC  = NSTEP*TSTEP
!!$
!!$IF(CTYPE == 'fc'.AND.LOBSC1) THEN
!!$  ISEC=ISEC+NSTEPINI*ISHOUR
!!$ENDIF
!!$
!!$IHOUR0=ISEC0/ISHOUR
!!$IHOUR = ISEC/ISHOUR
!!$IDAY  = IHOUR/IHDAY
!!$IF (ISEC <= 0) THEN
!!$  KSEC1(15) = 1
!!$  KSEC1(16) = 0
!!$  KSEC1(17) = 0
!!$  IF(CTYPE == 'an') THEN
!!$    KSEC1(18) = 0
!!$  ELSE
!!$    KSEC1(18) = 1
!!$  ENDIF
!!$ELSE
!!$  IF(KGRIBCD == NGRBMX2T.OR.KGRIBCD == NGRBMN2T.OR.KGRIBCD == NGRB10FG) THEN
!!$!       these parameters apply to time since the last post-processing step
!!$    ISTEPLPP = NSTEPLPP(KGRIBCD)
!!$    ISECLPP  = ISTEPLPP*TSTEP
!!$    IHOURLPP = ISECLPP/ISHOUR
!!$    IDAYLPP  = IHOURLPP/IHDAY
!!$    IF (IHOUR <= 255) THEN
!!$      KSEC1(15) = 1
!!$      KSEC1(16) = IHOURLPP
!!$      KSEC1(17) = IHOUR
!!$      KSEC1(18) = 2
!!$    ELSEIF (IHOUR <= 255*3) THEN
!!$      KSEC1(15) = 10
!!$      KSEC1(16) = IHOURLPP/3
!!$      KSEC1(17) = IHOUR/3
!!$      KSEC1(18) = 2
!!$    ELSEIF (IHOUR <= 255*6) THEN
!!$      KSEC1(15) = 11
!!$      KSEC1(16) = IHOURLPP/6
!!$      KSEC1(17) = IHOUR/6
!!$      KSEC1(18) = 2
!!$    ELSEIF (IHOUR <= 255*12) THEN
!!$      KSEC1(15) = 12
!!$      KSEC1(16) = IHOURLPP/12
!!$      KSEC1(17) = IHOUR/12
!!$      KSEC1(18) = 2
!!$    ELSEIF (IHOUR <= 255*24) THEN
!!$      KSEC1(15) = 2
!!$      KSEC1(16) = IDAYLPP
!!$      KSEC1(17) = IDAY
!!$      KSEC1(18) = 2
!!$    ELSE
!!$      KSEC1(15) = 2
!!$      KSEC1(16) = IDAY
!!$      KSEC1(17) = 0
!!$      KSEC1(18) = 10
!!$    ENDIF
!!$    NSTEPLPP(KGRIBCD) = NSTEP
!!$  ELSE
!!$    IF (IHOUR <= 255) THEN
!!$      KSEC1(15) = 1
!!$      KSEC1(16) = IHOUR
!!$      KSEC1(18) = 0
!!$    ELSEIF (IHOUR <= 65535) THEN
!!$      KSEC1(15) = 1
!!$      KSEC1(16) = IHOUR
!!$      KSEC1(18) = 10
!!$    ELSEIF (IHOUR <= 65535*3) THEN
!!$      KSEC1(15) = 10
!!$      KSEC1(16) = IHOUR/3
!!$      KSEC1(18) = 10
!!$    ELSEIF (IHOUR <= 65535*6) THEN
!!$      KSEC1(15) = 11
!!$      KSEC1(16) = IHOUR/6
!!$      KSEC1(18) = 10
!!$    ELSEIF (IHOUR <= 65535*12) THEN
!!$      KSEC1(15) = 12
!!$      KSEC1(16) = IHOUR/12
!!$      KSEC1(18) = 10
!!$    ELSE
!!$      KSEC1(15) = 2
!!$      KSEC1(16) = IDAY
!!$      KSEC1(18) = 10
!!$    ENDIF
!!$    KSEC1(17) = 0
!!$  ENDIF
!!$ENDIF
!!$KSEC1(19) = 0
!!$KSEC1(20) = 0
!!$
!!$!*        1.2   LEVEL(S)
!!$IF(CDLTYPE(1:3) == 'SFC') THEN
!!$  ILST = ISRCHEQ(NCSS,NSOILBGB(1,1),1,KGRIBCD)
!!$  ILSQ = ISRCHEQ(NCSS,NSOILBGB(1,2),1,KGRIBCD)
!!$  ILSI = ISRCHEQ(NCSS,NSOILBGB(1,3),1,KGRIBCD)
!!$  IF(ILST <= NCSS) THEN
!!$    KSEC1(7) = 112
!!$    ZBOT     = SUM(ZRDAT(1:ILST))
!!$    ZTOP     = ZBOT-ZRDAT(ILST)
!!$    KSEC1(8) = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
!!$    KSEC1(9) = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
!!$  ELSEIF(ILSQ <= NCSS) THEN
!!$    KSEC1(7) = 112
!!$    ZBOT     = SUM(ZRDAW(1:ILSQ))
!!$    ZTOP     = ZBOT-ZRDAW(ILSQ)
!!$    KSEC1(8) = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
!!$    KSEC1(9) = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
!!$  ELSEIF(ILSI <= NCSS) THEN
!!$    KSEC1(7) = 112
!!$    ZBOT     = SUM(ZRDAW(1:ILSI))
!!$    ZTOP     = ZBOT-ZRDAW(ILSI)
!!$    KSEC1(8) = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
!!$    KSEC1(9) = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
!!$  ELSE
!!$    KSEC1(7) = 1
!!$    KSEC1(8) = 0
!!$    KSEC1(9) = 0
!!$  ENDIF
!!$ELSE
!!$  WRITE(NULOUT,'('' PREGRBPHY - LEVEL TYPE NOT SUPPORTED '')')
!!$  CALL ABOR1('PREGRBPHY: ABOR1 CALLED')
!!$ENDIF
!!$
!!$!*        1.3   PARAMETER
!!$
!!$IF(KGRIBCD < 256) THEN
!!$  KSEC1(6) = KGRIBCD
!!$ELSEIF(KGRIBCD > 300 .AND. KGRIBCD <= 400) THEN
!!$  KSEC1(1)=210              ! Code table for GFL extra-fields
!!$  KSEC1(6) = KGRIBCD-200
!!$ELSE
!!$  WRITE(NULERR,*)'pregrbphy: INVALID GRIB CODE SUPPLIED!',KGRIBCD
!!$  WRITE(NULERR,*)'PLEASE USE <256 OR FROM 301 TO 400.'
!!$  CALL ABOR1('')
!!$ENDIF
!!$
!!$!*        1.4   PACKING
!!$IF(CDREPR == 'GG') THEN
!!$  IF(KGRIBCD == NGRBCC) THEN
!!$    KSEC4(2)  = 8
!!$  ELSEIF(KGRIBCD == NGRBSD.OR.KGRIBCD == NGRBFSR) THEN
!!$    KSEC4(2)  = 24
!!$  ELSEIF(KGRIBCD == NGRBCLWC.AND.CDLTYPE(1:2) == 'PL') THEN
!!$    KSEC4(2)  = 12
!!$  ELSEIF(KGRIBCD == NGRBCIWC.AND.CDLTYPE(1:2) == 'PL') THEN
!!$    KSEC4(2)  = 12
!!$  ELSE
!!$    KSEC4(2)  = 16
!!$  ENDIF
!!$  KSEC4(4)  = 0
!!$  KSEC4(17) = 0
!!$  KSEC4(18) = 0
!!$  KSEC4(19) = 0
!!$  KSEC4(20) = 0
!!$ELSE
!!$  WRITE(NULOUT,'('' PREGRBPHY - REPR .TYPE NOT SUPPORTED '')')
!!$  CALL ABOR1('PREGRBPHY: ABOR1 CALLED')
!!$ENDIF
!!$
!!$!*        1.5   TYPE OF DATA/NUMBER OF DATA POINTS
!!$
!!$IF(CDREPR == 'GG') THEN
!!$  IPTS = 0
!!$  IF(LLFPOSRES) THEN
!!$    ILATS = NLAT(1)
!!$    DO JGL=1,ILATS
!!$      IPTS = IPTS+NFPRGRI(JGL)
!!$    ENDDO
!!$  ELSE
!!$    ILATS = IDGLG
!!$    DO JGL=1,ILATS
!!$      IPTS = IPTS+PHYS_GRID%NLOENG(JGL)
!!$    ENDDO
!!$  ENDIF
!!$  IPTS=PHYS_GRID%NGPTOTG
!!$  KSEC4(1) = IPTS
!!$  KSEC4(3) = 0
!!$ELSE
!!$  WRITE(NULOUT,'('' PREGRBPHY - REPR .TYPE NOT SUPPORTED '')')
!!$  CALL ABOR1('PREGRBPHY: ABOR1 CALLED')
!!$ENDIF
!!$
!!$!*        1.6    VERTICAL CO-ORDINATE TABLE INCLUDED OR NOT
!!$KSEC2(12) = 0
!!$
!!$!*        1.7    ECMWF LOCAL GRIB
!!$IF(NLOCGRB == 1.AND.NTOTENS == 0) THEN
!!$  IF (ISEC <= 0) THEN
!!$    IF(CTYPE == 'an') THEN
!!$      KSEC1(39) = 2
!!$    ELSEIF(CTYPE == 'oi') THEN
!!$      KSEC1(39) = 4
!!$    ELSEIF(CTYPE == '3v') THEN
!!$      KSEC1(39) = 5
!!$    ELSEIF(CTYPE == '4v') THEN
!!$      KSEC1(39) = 6
!!$    ELSE
!!$      KSEC1(39) = 9
!!$    ENDIF
!!$  ELSE
!!$    IF(CTYPE == '4v') THEN
!!$      KSEC1(39) = 6
!!$    ELSE
!!$      KSEC1(39) = 9
!!$    ENDIF
!!$  ENDIF
!!$ENDIF
!!$
!!$!     Set local sectors when SVs computation (CONF 601)
!!$!     - KSEC1(37) = 9    (ECMWF local GRID use definition identifier)
!!$!     - KSEC1(39) = 62   (Type: 62 for SVs)
!!$!     - KSEC1(40) = 1035 (Stream: 1035 for ensemble)
!!$
!!$IF(NLOCGRB == 9.AND.IABS(NCONF)/100 == 6) THEN
!!$  KSEC1(37) = 9
!!$  KSEC1(39) = 62
!!$  KSEC1(40) = 1035
!!$ENDIF
!!$
!!$IF(NLOCGRB == 7.AND.IABS(NCONF)/100 == 8) THEN
!!$  KSEC1(42) = NSIM4D
!!$ENDIF
!!$
!!$IF (NCONF==131 .AND. LTWINC) THEN
!!$  KSEC1(1)  = 200
!!$  KSEC1(37) = 20
!!$  KSEC1(39) = 33
!!$  KSEC1(42) = NUPTRA
!!$  KSEC1(43) = MUPTRA
!!$ENDIF
!!$
!!$IF (KSEC1(39)==33.OR.KSEC1(39)==35) THEN
!!$  KSEC1(1)=200
!!$ENDIF
!!$
!!$CALL GSTATS(1718,1)
!!$
!     ------------------------------------------------------------------

!!$IF (LHOOK) CALL DR_HOOK('PREGRBPHY',1,ZHOOK_HANDLE)
END SUBROUTINE PREGRBPHY
