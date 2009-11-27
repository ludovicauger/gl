SUBROUTINE ESEIMPLS(KPROMA,KSTART,KPROF,PDT,PGM,&
 & PUT0 ,PVT0 ,PTT0 ,PSPD0 ,PSVD0,&
 & PUT0L,PVT0L,PTT0L,PSPD0L,PSP0L,&
 & PVIDT0     ,PTT0M,PSPD0M,PSP0M,&
 & PUSIC,PVSIC,PTSIC,PSPDSI,PSVDSI,PSPSIC)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOMCST   , ONLY : RG       ,RD
USE YOMDYN   , ONLY : BETADT   ,SITRA    ,VESL     ,XIDT
USE YOMGEM   , ONLY : RSTRET

!     ------------------------------------------------------------------
!**** *ESEIMPLS*

!     Purpose.
!     --------
!      Compute semi-implicit correction terms for large-scale fields

!**   Interface.
!     ----------
!        *CALL* *ESEIMPLS

!        Explicit arguments :
!        --------------------

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ALADIN documentation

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
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)                  :: PUT0(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVT0(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTT0(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)                  :: PUT0L(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVT0L(KPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVIDT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDSI(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(KPROMA) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSIT  (KPROMA,NFLEVG), ZSID  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (KPROMA,NFLEVG), ZSIDL (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (KPROMA,NFLEVG), ZSIDM (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (KPROMA      )
REAL(KIND=JPRB) :: ZSISPL(KPROMA      ), ZSISPM(KPROMA       )
REAL(KIND=JPRB) :: ZSIPD (KPROMA,NFLEVG), ZSIPD9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPDL(KPROMA,NFLEVG), ZSIVD (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPDM(KPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF

REAL(KIND=JPRB) :: ZBDT, ZDIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "siseve.intfb.h"
#include "sidd.intfb.h"
#include "sigam.intfb.h"
#include "siptp.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESEIMPLS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LSLAG) THEN
  IF (LTWOTL) THEN
    ZBDT=BETADT*(1.0_JPRB+VESL)*(1.0_JPRB+XIDT)
  ELSE
    ZBDT=BETADT*(1.0_JPRB+VESL)
  ENDIF
ELSE
  ZBDT=BETADT
ENDIF

!*       1.    SEMI-IMPLICIT.
!              --------------

! k.y.: not yet properly coded for the future option LESIDG.
!$OMP parallel do
DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZSID(JROF,JLEV)=-PVIDT0(JROF,JLEV)&
     & * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))  
    ZSITL(JROF,JLEV)=-PTT0L(JROF,JLEV)
    ZSITM(JROF,JLEV)=-PTT0M(JROF,JLEV)
  ENDDO
ENDDO
!$OMP end parallel do

IF(LNHDYN) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZSIPD9(JROF,JLEV)=-PSPD0(JROF,JLEV)
      ZSIVD (JROF,JLEV)=-PSVD0(JROF,JLEV)
      ZSIPDL(JROF,JLEV)=-PSPD0L(JROF,JLEV)
      ZSIPDM(JROF,JLEV)=-PSPD0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

DO JROF=KSTART,KPROF
  ZSISPL(JROF)=-PSP0L(JROF)
  ZSISPM(JROF)=-PSP0M(JROF)
ENDDO

IPROFS=KPROF-KSTART+1
IF(LNHDYN) THEN
  ZDIM = RG*RG/(RD*SITRA)

  CALL SIPTP(KPROMA,1,ZSID(KSTART,1),ZSIVD(KSTART,1),&
   & ZSIPD(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)  
  CALL SIDD (KPROMA,1,ZSIDL(KSTART,1),ZSIVD(KSTART,1),&
   & ZSIPDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)  
  CALL SIDD (KPROMA,1,ZSIDM(KSTART,1),ZSIVD(KSTART,1),&
   & ZSIPDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)  
  CALL SISEVE (KPROMA,1,ZSIPD9(KSTART,1),ZSIVD(KSTART,1),IPROFS)

ELSE

  CALL SITNU(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
  CALL SIGAM(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
  CALL SIGAM(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

ENDIF

!$OMP parallel do
DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*0.5_JPRB
    PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*0.5_JPRB
    PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*0.5_JPRB
  ENDDO
ENDDO
!$OMP end parallel do

IF(LNHDYN) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSPDSI(JROF,JLEV)= -ZBDT*ZSIPD(JROF,JLEV)*PDT*0.5_JPRB
      PSVDSI(JROF,JLEV)= -ZBDT*ZSIVD(JROF,JLEV)*ZDIM*PDT*0.5_JPRB
    ENDDO
  ENDDO
ENDIF

DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*0.5_JPRB
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESEIMPLS',1,ZHOOK_HANDLE)
END SUBROUTINE ESEIMPLS
