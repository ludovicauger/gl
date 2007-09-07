SUBROUTINE ECVARU2I

#ifdef DOC
!**** *ECVARU2I*    - INVERSE TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM T, ln Ps to P - Inverse

!**   INTERFACE.
!     ----------

!        *CALL* *ECVARU2I*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MATMUL*- Fortran 90 intrinsic

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA         *CNRM/GMAP/EXT*   (based on CVARU2I)

!     MODIFICATIONS.
!     --------------
!        Original: 97:05:15
!        Modified: 97:11:13  A. Horanyi  phasing with ARPEGE
!        Modified: 98:07:08  C. Soci   - phasing with cy19 of ARPEGE
!        Modified: 98:12:10  C.Fischer - phasing with cy20 (mysetb -> mysetn)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Janousek: 2005-05-20 TRMTOS,TRSTOM call with all agrs optional
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX   ,NMSMAX ,NSPEC2
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMSPJB  , ONLY : SPJB
USE YOMJG    , ONLY : FP2TPS
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V ,NPSP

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

#include "fkstar.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECVARU2I',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

! ky: has to be changed by CALL ETRMTOS in the future!!
IF (NPSP==1) ZSP=SPJB%SPR
CALL TRMTOS(&
 & PSPT=SPJB%TEM,PSPSP=ZSP,&
 & PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))
  CALL MXMAOP(FP2TPS(1,1,IKSTAR),1,NFLEVG+1,&
   & ZSPTG(1,JSP),1,NFLEVG,ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,NFLEVG,1)  

  ZSPTG(1:NFLEVG,JSP) = ZTPS(1:NFLEVG)
  ZSPSPG(JSP) = ZTPS(NFLEVG+1)
ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

! ky: has to be changed by CALL ETRSTOM in the future!!
CALL TRSTOM(&
 & PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 & PSPT=SPJB%TEM,PSPSP=ZSP)

IF (NPSP==1) SPJB%SPR=ZSP

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECVARU2I',1,ZHOOK_HANDLE)
END SUBROUTINE ECVARU2I
