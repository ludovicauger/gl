SUBROUTINE ECVARU2IAD

!**** *ECVARU2IAD*    - INVERSE TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM T, ln Ps to P - Inverse

!**   INTERFACE.
!     ----------

!        *CALL* *ECVARU2IAD*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MXMAOP*- matrix multiplication

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      S. ISSARA          *CNRM/GMAP/EXT*  (based on CVARU2IAD)
!      Original: 97:05:15

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Janousek: 2005-05-20 TRMTOS,TRSTOM call with all agrs optional
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX    ,NMSMAX  ,NSPEC2
USE YOMDIMV  , ONLY : NFLEVG
USE YOMLAP   , ONLY : YRLAP 
USE YEMLAP   , ONLY : YRLEP
USE YOMJG    , ONLY : JB_STRUCT  ! FP2TPS, JB_DATA%SPJB
USE YOMMP    , ONLY : NPTRSV   ,NSPEC2V ,NPSP
USE YOMMP0   , ONLY : MYSETN
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP

REAL(KIND=JPRB) :: ZTPS(NFLEVG+1)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZSP(NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "mxmaop.h"
END INTERFACE

#include "fkstar.func.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECVARU2IAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

IF (NPSP==1) ZSP=JB_STRUCT%JB_DATA%SPJB%SPR
CALL TRMTOS(&
 & PSPT=JB_STRUCT%JB_DATA%SPJB%TEM,PSPSP=ZSP,&
 & PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=YRLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YRLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZSPTG(1:NFLEVG,JSP) = 0.0_JPRB

  ZTPS(NFLEVG+1) = ZSPSPG(JSP)
  ZSPSPG(JSP) = 0.0_JPRB

!EA     ZSPTG(1:NFLEVG,JSP) =
!EA  & MATMUL(ZTPS(1:NFLEVG+1),JB_STRUCT%JB_DATA%FP2TPS(1:NFLEVG+1,1:NFLEVG,IN))
  CALL MXMAOP(JB_STRUCT%JB_DATA%FP2TPS(:,:,IKSTAR),NFLEVG+1,1,&
   & ZTPS,1,NFLEVG+1,ZSPTG(1,JSP),1,NFLEVG,&
   & NFLEVG,NFLEVG+1,1)  

ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(&
 & PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 & PSPT=JB_STRUCT%JB_DATA%SPJB%TEM,PSPSP=ZSP)
IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SPR=ZSP

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECVARU2IAD',1,ZHOOK_HANDLE)
END SUBROUTINE ECVARU2IAD
