SUBROUTINE JGNR (CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PGEMU,KMAPMOCV,&
                 &PVORT0,PDIVT0,PHGTT0,PQT0,PO3T0,PSVT0,PSPT0,&
                 &PVORT1,PDIVT1,PHGTT1,PQT1,PO3T1,PSVT1,PSPT1)

!      JGNR - Normalization by standard deviations of background error

!     Arguments :
!     -----------
!     Input:
!       CDCONF - configuration of work
!       KGL1, KGL2 - first and last latitude of computations
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       KSTGLO - global offset
!       PVORT0 - zonal wind at time t
!       PDIVT0 - meridional wind at time t
!       PHGT0  - temperature at time t
!       PQT0   - specific humidity at time t
!       PO3T0  - ozone at time t
!       PSVT0  - passive tracer at time t
!       PSPT0  - surface pressure variable at time t
!     Output:
!       PVORT1 - zonal wind at time t + dt
!       PDIVT1 - meridional wind at time t + dt
!       PHGT1  - temperature at time t + dt
!       PQT1   - specific humidity at time t + dt
!       PO3T1  - ozone at time t + dt
!       PSVT1  - passive tracer at time t + dt
!       PSPT1  - surface pressure variable at time t + dt

!     Author:  W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 90-03-09.
!     MODIFIED W HECKLEY 91-01-20
!     Bill Heckley/Mats Hamrud 911015:Use MIOLIB for IO on forecast error files
!     Bill Heckley 04:02:92 - Use of either P or T as mass variable
!     Bill Heckley 10:03:92 - Projection onto vertical eigenvectors
!     Bill Heckley 30:03:92 - IO scheme
!     E Andersson  09:03:94 - Avoid IO if LNONSEP, u,v,P
!     M. Fisher    20:09:95 - Univariate tropics
!     Mats Hamrud  95-12-15   Remove NFGM .ne. 1, cleaning
!     Mats Hamrud  96-03-15   Preparation for message passing 
!     F. Bouttier  96-04-17   Modification of vertical correlations
!     J. Derber    96-07-17   Implement LJGBAL option
!     F. Bouttier  96-07-17   Correct comments
!     M. Fisher    01:08:96 - Normalize vorticity and divergence with
!                             vorticity errors rather than wind errors.
!     E.Andersson  96-10-15   Re-introduce LCFCE (=const bg errors)
!     M.Fisher     96-12-05   LCFCE now done by setting ZFCE constant
!     M.Fisher     97-10-17   Split JGNR and JGNRI and remove JGNRAD
!     E.Holm       98-01-12   Included ozone
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFPASS   ,NPROMA   ,LSPO3
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LMESSP
USE YOMJG    , ONLY : LIOFCE   ,LNOQ     ,LJGTROP  ,LJGUTRP  ,&
            &LJGG     ,LJGR     ,LJGU     ,LMOCV    ,LSTABAL  ,&
            &FMOCVV   ,FMOCVD   ,FMOCVP   ,NIOFCE   ,NOFCEF   ,&
            &NPCKFFCE ,NEXPBFCE ,RLJGMV   ,RLJGUV   ,RJGMUR
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,NLATPBF
USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBZ   ,NFCEBQ   ,&
            &NFCEBO3  ,NFCEBTU  ,NFCEBD   ,NFCEBSPU ,FCEBUF   ,&
            &NSTAFCEB


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KNUMB
INTEGER_M :: KSTGLO


CHARACTER*1 CDCONF

REAL_B :: PVORT0(NPROMA,NFLEVG), PDIVT0(NPROMA,NFLEVG)
REAL_B :: PHGTT0(NPROMA,NFLEVG), PQT0  (NPROMA,NFLEVG)
REAL_B :: PO3T0 (NPROMA,NFLEVG), PSVT0 (NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0 (NPROMA)

REAL_B :: PVORT1(NPROMA,NFLEVG), PDIVT1(NPROMA,NFLEVG)
REAL_B :: PHGTT1(NPROMA,NFLEVG), PQT1  (NPROMA,NFLEVG)
REAL_B :: PO3T1 (NPROMA,NFLEVG), PSVT1 (NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT1 (NPROMA)

REAL_B :: PGEMU(NPROMA)
INTEGER_M :: KMAPMOCV(NPROMA)

REAL_B :: ZTROPM(NPROMA),ZTROPVO(NPROMA),ZTROPD(NPROMA)
REAL_B :: ZBX(NFLEVG),ZBY(NFLEVG)
REAL_B,TARGET  :: ZFCE   (NPROMA,NOFCEF)
REAL_B,POINTER :: ZFCEVO (:,:)
REAL_B,POINTER :: ZFCEHGT(:,:)
REAL_B,POINTER :: ZFCEQ  (:,:)
REAL_B,POINTER :: ZFCEO3 (:,:)
REAL_B,POINTER :: ZFCETU (:,:)
REAL_B,POINTER :: ZFCED  (:,:)
REAL_B,POINTER :: ZFCESPU(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IPCT, IST, ISTC, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZFI, ZLAT, ZTMIN, ZTROP, ZTROP2, ZWIDTH


INTERFACE
#include "sc2rdg.h"
END INTERFACE
!     ------------------------------------------------------------------

IF (CDCONF /= 'G' .AND. CDCONF /= 'W') THEN
  WRITE(*,'('' INVALID CDCONF, IN JGNR:'',A)') CDCONF
  CALL ABOR1('JGNR: ABOR1 CALLED')
ENDIF

IF (LMESSP) THEN
  IST   = 1
  IEND  = KNUMB
  ISTC  = 1
  IENDC = KNUMB
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
  ISTC  = NCIST(KGL1)
  IENDC = NCIEND(KGL2)
ENDIF
IPCT = NLATPBF(KGL1)
CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,&
 &FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,LIOFCE,&
 &ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

IF (LSTABAL) THEN
  ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
  ZFCED   => ZFCE(:,NFCEBD +1:NFCEBD +NFLEVG)
  ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
  IF (LSPO3) ZFCEO3  => ZFCE(:,NFCEBO3+1:NFCEBO3+NFLEVG)
  ZFCETU  => ZFCE(:,NFCEBTU+1:NFCEBTU+NFLEVG)
  ZFCESPU => ZFCE(:,NFCEBSPU+1)
ELSE
  ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
  ZFCEHGT => ZFCE(:,NFCEBZ +1:NFCEBZ +NFLEVG)
  ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
ENDIF

!     *        CALCULATE FACTORS WITH WHICH TO MODIFY SIGMAS IN THE TROPICS

ZTROPM(:)  = _ONE_
ZTROPVO(:) = _ONE_
ZTROPD(:)  = _ONE_

IF (LJGTROP .AND. .NOT.LSTABAL) THEN
  DO JROF=IST,IEND
    ZLAT=ABS( ASIN(PGEMU(JROF)) )
    ZLAT=MAX(ZLAT-5._JPRB*RPI/180._JPRB,_ZERO_)
    ZWIDTH=RPI/12._JPRB
    IF (ZLAT < ZWIDTH ) THEN
      ZFI=ZLAT*(RPI/_TWO_)/ZWIDTH
      ZTROP=0.995_JPRB-0.99_JPRB*COS(ZFI)
      ZTROP2=0.995_JPRB-0.99_JPRB*_HALF_*COS(ZFI)
    ELSE
      ZTROP=0.995_JPRB
      ZTROP2=0.995_JPRB
    ENDIF

    IF (LJGG) THEN
      ZTROPM(JROF)  = ZTROPM(JROF)*(_ONE_+_TWO_*(_ONE_-ZTROP))
      ZTROPD(JROF)  = ZTROPD(JROF)*ZTROP2
    ELSEIF (LJGR) THEN
      ZTROPVO(JROF)  = ZTROPVO(JROF)*ZTROP2
    ENDIF
  ENDDO
ENDIF

IF (LJGUTRP .AND. .NOT.LSTABAL) THEN
  DO JROF=IST,IEND
    ZLAT=ABS( ASIN(PGEMU(JROF)) )
    ZLAT=MAX(ZLAT-RLJGUV*RPI/180._JPRB,_ZERO_)
    ZWIDTH=RPI*(RLJGMV-RLJGUV)/180._JPRB
    ZTMIN = RJGMUR/SQRT(RJGMUR*RJGMUR +_ONE_)
    IF (ZLAT < ZWIDTH ) THEN
      ZFI   = ZLAT*RPI/ZWIDTH
      ZTROP = ZTMIN + (_ONE_-ZTMIN)*_HALF_*(_ONE_-COS(ZFI))
    ELSE
      ZTROP=_ONE_
    ENDIF

    IF (LJGG) THEN
      ZTROPM(JROF)  = ZTROPM(JROF) *ZTROP
      ZTROPVO(JROF) = ZTROPVO(JROF)*ZTROP
      ZTROPD(JROF)  = ZTROPD(JROF) *ZTROP
    ELSEIF (LJGR) THEN
      ZTROPM(JROF)  = ZTROPM(JROF) *ZTROP
      ZTROPVO(JROF) = ZTROPVO(JROF)*ZTROP
      ZTROPD(JROF)  = ZTROPD(JROF) *ZTROP
    ELSEIF (LJGU) THEN
      ZTROPM(JROF)  = ZTROPM(JROF) *SQRT(_ONE_-ZTROP*ZTROP)
      ZTROPVO(JROF) = ZTROPVO(JROF)*SQRT(_ONE_-ZTROP*ZTROP)
      ZTROPD(JROF)  = ZTROPD(JROF) *SQRT(_ONE_-ZTROP*ZTROP)
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!     *    1.   NORMALIZATION BY FORECAST ERRORS

!                   Vorticity

DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    PVORT1(JROF,JLEV) = PVORT0(JROF,JLEV)*ZTROPVO(JROF)/ZFCEVO(JROF,JLEV)
  ENDDO
ENDDO

!                   Divergence

IF (LSTABAL) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PDIVT1(JROF,JLEV) = PDIVT0(JROF,JLEV)/ZFCED(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PDIVT1(JROF,JLEV) = PDIVT0(JROF,JLEV)*ZTROPD(JROF)/ZFCEVO(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!                  Mass or Temperature

IF (LSTABAL) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PHGTT1(JROF,JLEV) = PHGTT0(JROF,JLEV)/ZFCETU(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PHGTT1(JROF,JLEV) = PHGTT0(JROF,JLEV)*ZTROPM(JROF)/ZFCEHGT(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!                 Specific humidity

IF (CDCONF == 'G' .AND. .NOT.LNOQ) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PQT1(JROF,JLEV) = PQT0(JROF,JLEV)/ZFCEQ(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PQT1(JROF,JLEV) = PQT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!                 Ozone

IF (LSTABAL.AND.LSPO3) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PO3T1(JROF,JLEV) = PO3T0(JROF,JLEV)/ZFCEO3(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF


!                 Passive Tracer

PSVT1(IST:IEND,:,:) = _ZERO_

!                 Surface pressure

IF (LSTABAL) THEN
  DO JROF=IST,IEND
    PSPT1(JROF) = PSPT0(JROF)/ZFCESPU(JROF)
  ENDDO
ELSE
  DO JROF=IST,IEND
    PSPT1(JROF) = _ZERO_
  ENDDO
ENDIF

!          1.5 Modification of vertical correlations

IF (LMOCV) THEN
  DO JROF=IST,IEND
    IF (KMAPMOCV(JROF)>0) THEN
!                                 Vorticity
      ZBX(:)=PVORT1(JROF,:)
      CALL MXVA(FMOCVV(1,1,1,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,&
       &ZBY,1,NFLEVG,NFLEVG)
      PVORT1(JROF,:)=ZBY(:)
!                                 Divergence
      ZBX(:)=PDIVT1(JROF,:)
      CALL MXVA(FMOCVD(1,1,1,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,&
       &ZBY,1,NFLEVG,NFLEVG)
      PDIVT1(JROF,:)=ZBY(:)
!                                 Mass
      ZBX(:)=PHGTT1(JROF,:)
      CALL MXVA(FMOCVP(1,1,1,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,&
       &ZBY,1,NFLEVG,NFLEVG)
      PHGTT1(JROF,:)=ZBY(:)
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGNR
