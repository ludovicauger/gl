SUBROUTINE ESEIMPLS(PGM,PGT3GMV,PGT3GMVS)
 
!**** *ESEIMPLS*

!      Compute semi-implicit correction terms for large-scale fields

!     Purpose :
!     -------
 
!** Interface : 
!   ---------- 
!              *CALL* *ESEIMPLS(....) 

!              Explicit arguments : 
!              ------------------- 
!              PGM     :
!              PGT3GMV : coupler for GMV fields
!              PGT3GMVS: coupler for GMVS fields

!          Implicit arguments :
!          -------------------

!     Method.
!     ------

!     Externals.
!     ---------

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     -------
!     G. Radnoti

!     Modifications.
!     --------------
!        Original: 94-01-18
!        01-04-93 M.Janousek - implementation of the decentering param. for SL
!        10-02-95 R.Bubnova  - implementation of the non hydrostatic S.-I.
!        Modified 96-06-12 : L.D. ->AL06
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        J.Vivoda and K. Yessad 15-May-2006: bug correction + cleanings
!        Y.Seity 26-Sept.-2006 : OMP from NEC
!        K. Yessad (Aug 2009): cleaning
!        I. Santos and I. Martinez (Mar 2010): RTM variable map factor.
!        K. Yessad (May 2010): gather some non externalisable code.
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,LNHDYN   ,LPC_FULL ,LSLAG    ,LTWOTL
USE YOMDYNA  , ONLY : LNH_PDVD ,LNH_GEOGW
USE YOMDYN   , ONLY : BETADT   ,SITRA    ,VESL     ,XIDT     ,TDT      ,NCURRENT_ITER
USE YOMDIM   , ONLY : NFLEVG
USE YEMGT3B  , ONLY : NEDLST
USE YOMGMV   , ONLY : YT0
USE YOMCST   , ONLY : RG       ,RD
USE YEMDYN   , ONLY : LESIDG
USE YOMGEM   , ONLY : RSTRET

!---------------------------------------------------------------------- 

IMPLICIT NONE 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NEDLST)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT3GMV(NEDLST,NFLEVG,YT0%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT3GMVS(NEDLST,YT0%NDIMS)

!---------------------------------------------------------------------- 

INTEGER(KIND=JPIM) :: ISTART, IPROFS, JLEV, JROF

REAL(KIND=JPRB) :: ZUSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZVSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZTSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZPDSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZVDSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZSPSIC(NEDLST) 

REAL(KIND=JPRB) :: ZSIT  (NEDLST,NFLEVG), ZSID  (NEDLST,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (NEDLST,NFLEVG), ZSIDL (NEDLST,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (NEDLST,NFLEVG), ZSIDM (NEDLST,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (NEDLST      )
REAL(KIND=JPRB) :: ZSISPL(NEDLST      ), ZSISPM(NEDLST       )
REAL(KIND=JPRB) :: ZSIPD (NEDLST,NFLEVG), ZSIPD9(NEDLST,NFLEVG)
REAL(KIND=JPRB) :: ZSIPDL(NEDLST,NFLEVG), ZSIVD (NEDLST,NFLEVG)
REAL(KIND=JPRB) :: ZSIPDM(NEDLST,NFLEVG)

REAL(KIND=JPRB) :: ZDT, ZBDT, ZDIM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------- 

#include "abor1.intfb.h"
#include "siseve.intfb.h"
#include "sidd.intfb.h"
#include "sigam.intfb.h"
#include "siptp.intfb.h"
#include "sitnu.intfb.h"

!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESEIMPLS',0,ZHOOK_HANDLE)
!---------------------------------------------------------------------- 
 
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS

IF(NCONF/100 /= 7.AND.(NCURRENT_ITER == 0.OR.LPC_FULL)) THEN

  ! * Compute linear terms from PGT3GMV and PGT3GMVS, put them in Z[X]SIC.

  ZDT=TDT
  ISTART=1

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZBDT=BETADT*(1.0_JPRB+VESL)*(1.0_JPRB+XIDT)
    ELSE
      ZBDT=BETADT*(1.0_JPRB+VESL)
    ENDIF
  ELSE
    ZBDT=BETADT
  ENDIF

  ZDIM = RG*RG/(RD*SITRA)

  IF (LESIDG) THEN
!$OMP parallel do
    DO JLEV=1,NFLEVG
      DO JROF=ISTART,NEDLST
        ZSID(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MDIV)
        ZSITL(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MTL)
        ZSITM(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MTM)
      ENDDO
    ENDDO
!$OMP end parallel do
  ELSE
!$OMP parallel do
    DO JLEV=1,NFLEVG
      DO JROF=ISTART,NEDLST
        ZSID(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MDIV)&
         & * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
        ZSITL(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MTL)
        ZSITM(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MTM)
      ENDDO
    ENDDO
!$OMP end parallel do
  ENDIF

  IF(LNHDYN) THEN
    DO JLEV=1,NFLEVG
      DO JROF=ISTART,NEDLST
        ZSIPD9(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MSPD)
        ZSIVD (JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MSVD)
        ZSIPDL(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MSPDL)
        ZSIPDM(JROF,JLEV)=-PGT3GMV(JROF,JLEV,YT0%MSPDM)
      ENDDO
    ENDDO
  ENDIF

  DO JROF=ISTART,NEDLST
    ZSISPL(JROF)=-PGT3GMVS(JROF,YT0%MSPL)
    ZSISPM(JROF)=-PGT3GMVS(JROF,YT0%MSPM)
  ENDDO

  IPROFS=NEDLST-ISTART+1
  IF(LNHDYN.AND.LNH_PDVD) THEN

    CALL SIPTP(NEDLST,1,ZSID(ISTART,1),ZSIVD(ISTART,1),&
     & ZSIPD(ISTART,1),ZSIT(ISTART,1),ZSISP(ISTART),IPROFS)
    CALL SIDD (NEDLST,1,ZSIDL(ISTART,1),ZSIVD(ISTART,1),&
     & ZSIPDL(ISTART,1),ZSITL(ISTART,1),ZSISPL(ISTART),IPROFS)
    CALL SIDD (NEDLST,1,ZSIDM(ISTART,1),ZSIVD(ISTART,1),&
     & ZSIPDM(ISTART,1),ZSITM(ISTART,1),ZSISPM(ISTART),IPROFS)
    CALL SISEVE (NEDLST,1,ZSIPD9(ISTART,1),ZSIVD(ISTART,1),IPROFS)

  ELSEIF(LNHDYN.AND.LNH_GEOGW) THEN

    ! not yet coded, must match parts 5.2 and 6.2 of CPEULDYN
    ! (piece of code calling SITNU and SIVDERI).
    CALL ABOR1(' ESEIMPLS: case LNHDYN.AND.LNH_GEOGW not coded.')

  ELSE

    CALL SITNU(NEDLST,1,ZSID(ISTART,1),ZSIT(ISTART,1),ZSISP(ISTART),IPROFS)
    CALL SIGAM(NEDLST,1,ZSIDL(ISTART,1),ZSITL(ISTART,1),ZSISPL(ISTART),IPROFS)
    CALL SIGAM(NEDLST,1,ZSIDM(ISTART,1),ZSITM(ISTART,1),ZSISPM(ISTART),IPROFS)

  ENDIF

!$OMP parallel do
  DO JLEV=1,NFLEVG
    DO JROF=ISTART,NEDLST
      ZUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*ZDT*0.5_JPRB
      ZVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*ZDT*0.5_JPRB
      ZTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*ZDT*0.5_JPRB
    ENDDO
  ENDDO
!$OMP end parallel do

  IF(LNHDYN) THEN
    DO JLEV=1,NFLEVG
      DO JROF=ISTART,NEDLST
        ZPDSIC(JROF,JLEV)= -ZBDT*ZSIPD(JROF,JLEV)*ZDT*0.5_JPRB
        ZVDSIC(JROF,JLEV)= -ZBDT*ZSIVD(JROF,JLEV)*ZDIM*ZDT*0.5_JPRB
      ENDDO
    ENDDO
  ENDIF

  DO JROF=ISTART,NEDLST
    ZSPSIC(JROF)= -ZBDT*ZSISP(JROF)*ZDT*0.5_JPRB
  ENDDO

  ! * Increment PGT3GMV and PGT3GMVS with Z[X]SIC.
   
!$OMP parallel
!$OMP workshare
  PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU) &
   & +ZUSIC(1:NEDLST,1:NFLEVG)
  PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV) &
   & +ZVSIC(1:NEDLST,1:NFLEVG)
  PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT) &
   & +ZTSIC(1:NEDLST,1:NFLEVG)
!$OMP end workshare nowait
 
  IF (LNHDYN) THEN
!$OMP workshare
    PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD) &
     & +ZPDSIC(1:NEDLST,1:NFLEVG)
    PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD) &
     & +ZVDSIC(1:NEDLST,1:NFLEVG)
!$OMP end workshare nowait
  ENDIF
  
!$OMP workshare
  PGT3GMVS(1:NEDLST,YT0%MSP)=PGT3GMVS(1:NEDLST,YT0%MSP)+ZSPSIC(1:NEDLST)
!$OMP end workshare
!$OMP end parallel

ENDIF

!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESEIMPLS',1,ZHOOK_HANDLE)
END SUBROUTINE ESEIMPLS
