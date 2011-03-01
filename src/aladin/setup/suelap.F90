SUBROUTINE SUELAP

!**** *SUELAP * - Routine to initialize the Laplace space working common
!                           for ALADIN
!     Purpose.
!     --------
!           Initialize COMMON YEMLAP , initialize pointer arrays.

!**   Interface.
!     ----------
!        *CALL* *SUELAP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24
!        Modified : 96-02-01 A. Horanyi reorganization of spectral arrays
!        Modified : 97-11-13 A. Horanyi introduction of NVALUE and MVALUE
!        Modified : 97-11-21 R. El Khatib remove NCPL2MG, NCPL4MG ;
!                      set NCPLM, NCPL2M, NCPL4M, NPME as global adresses
!        Modified : 98-12-11 C.Fischer compute NESPZERO
!        R. El Khatib : 01-08-07 Pruning options
!        R. El Khatib : 02-05-07 Cleaning i=on printouts
!        C. Fischer   : 03-04-07 Modified layout for nespzero
!        C. Fischer   : 03-09-29 Remove nvaindx (useless since Tremollet)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!        I. Santos, I. Martinez : Mar 2010 Elliptic truncation settings, NSE0L
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NUMP     ,NSPEC2   ,NSPEC2G
USE YOMCT0   , ONLY : LOUTPUT  ,NCONF    ,NPRINTLEV
USE YEMGEO   , ONLY : EXWN     ,EYWN
USE YOMLAP   , ONLY : NSPINDX  ,NSPINDXG ,NSPNSUM  ,NVALUE   ,&
 & MYMS     ,NSE0L
USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,NCPLM    ,NCPL2N   ,&
 & NCPL4N   ,NCPLN    ,RLEPDIN  ,RLEPINN  ,RLEPDIM  ,&
 & RLEPINM  ,NESM0    ,NESM0G   ,NPME     ,NPNE     ,&
 & MVALUE   ,NESPZERO  
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYSETW   ,NPROCM
USE YEMDIM   , ONLY : NISNAX   ,NISMAX

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: I, IC, ICONF, IM, ISEFRE, JJ, JJP, JM, JMLOC, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELAP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    Initialize Laplace space positioning.
!              -------------------------------------

DO JM=0,NMSMAX
  NCPLM (JM) = 1*(NISNAX(JM)+1)
  NCPL2M(JM) = 2*(NISNAX(JM)+1)
  NCPL4M(JM) = 4*(NISNAX(JM)+1)
ENDDO
NESM0G(0)=1
NPME(0)=1
DO JM=1,NMSMAX
  NESM0G(JM)=NESM0G(JM-1)+NCPL4M(JM-1)
  NPME  (JM)=NCPLM (JM-1)+NPME  (JM-1)
ENDDO

DO JN=0,NSMAX
  NCPLN (JN) = 1*(NISMAX(JN)+1)
  NCPL2N(JN) = 2*(NISMAX(JN)+1)
  NCPL4N(JN) = 4*(NISMAX(JN)+1)
ENDDO
NPNE(0)=1
DO JN=1,NSMAX
  NPNE(JN)=NCPLN(JN-1)+NPNE(JN-1)
ENDDO

ALLOCATE(NSE0L(NUMP))
IC=0
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  NSE0L(JMLOC)=IC
  IC=IC+NISNAX(IM)+1
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='('' NCPL2M,NCPLM'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL2M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPLM
  WRITE(UNIT=NULOUT,FMT='('' NCPL2N,NCPLN'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPL2N
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')NCPLN
  WRITE(UNIT=NULOUT,FMT='('' NPME'')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I5))')NPME
  WRITE(UNIT=NULOUT,FMT='('' NPNE'')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I5))')NPNE
  WRITE(UNIT=NULOUT,FMT='('' NESM0G'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I6))')NESM0G
  WRITE(UNIT=NULOUT,FMT='('' NCPL4M,NESM0'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I5))')NCPL4M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I5))')NESM0
ENDIF

!      -----------------------------------------------------------------

!*       2.    Initialize Laplacian operator and its inverse.
!              ----------------------------------------------

DO JM=0,NMSMAX
  DO JN=1,NCPLM(JM)-1
    RLEPDIM(NPME(JM)+JN)=-((REAL(JM,JPRB)**2)*(EXWN**2)+&
     & (REAL(JN,JPRB)**2)*(EYWN**2))  
    RLEPINM(NPME(JM)+JN)=1.0_JPRB/RLEPDIM(NPME(JM)+JN)
  ENDDO
ENDDO

DO JM=1,NMSMAX
  RLEPDIM(NPME(JM))=-(REAL(JM,JPRB)**2)*(EXWN**2)
  RLEPINM(NPME(JM))=1.0_JPRB/RLEPDIM(NPME(JM))
ENDDO
RLEPDIM(NPME(0))=0.0_JPRB
RLEPINM(NPME(0))=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / X AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPDIM
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / X AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPINM
ENDIF

DO JN=0,NSMAX
  DO JM=1,NCPLN(JN)-1
    RLEPDIN(NPNE(JN)+JM)=-((REAL(JN,JPRB)**2)*(EYWN**2)+&
     & (REAL(JM,JPRB)**2)*(EXWN**2))  
    RLEPINN(NPNE(JN)+JM)=1.0_JPRB/RLEPDIN(NPNE(JN)+JM)
  ENDDO
ENDDO

DO JN=1,NSMAX
  RLEPDIN(NPNE(JN))=-(REAL(JN,JPRB)**2)*(EYWN**2)
  RLEPINN(NPNE(JN))=1.0_JPRB/RLEPDIN(NPNE(JN))
ENDDO
RLEPDIN(NPNE(0))=0.0_JPRB
RLEPINN(NPNE(0))=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / Y AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPDIN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / Y AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')RLEPINN
ENDIF

!      -----------------------------------------------------------------

!*       3.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------

ICONF=NCONF/100

I=0
DO JN=0,NSMAX
  DO JM=0,NCPLN(JN)-1
    IF (NPROCM(JM) == MYSETW) THEN
      DO JJP=1,4
        I=I+1
        NSPINDX(I)=NESM0(JM)+4*JN+(JJP-1)
      ENDDO
    ENDIF
  ENDDO
  NSPNSUM(JN)=I
ENDDO
!     Relationship between degree of freedom and wavenumbers
!     (needed for variational)
IC=1
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JN=0,NCPLM(IM)-1
    DO JJ=0,3
      NVALUE(IC+JJ)=JN
      MVALUE(IC+JJ)=IM
    ENDDO
    IC=IC+4
  ENDDO
ENDDO
IC=IC-1
IF (IC /= NSPEC2) THEN
  WRITE(NULOUT,*) 'PROBLEM WITH NVALUE, MVALUE CALULATIONS'
  CALL ABOR1('SUELAP : ABOR1 CALLED')
ENDIF

IF (ICONF /= 0.AND.ICONF /= 2) THEN
  I=0
  DO JN=0,NSMAX
    DO JM=0,NCPLN(JN)-1
      DO JJP=1,4
        I=I+1
        NSPINDXG(I)=NESM0G(JM)+4*JN+(JJP-1)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!       Global and local addresses of those spectral coefficients which are always zero:
! from AL11T2 to AL25T2: nespzero contained all zeros both for n=0 and m=0
! therefore it was dimensioned (0:2*(NSMAX+NMSMAX+1))
! from AL26 onwards, nespzero only contains the zeros for m=0
! thus it is dimensioned (1:2*(NSMAX+1))
! all the n=0 zeros are addressed via NESM0 or NESM0G 
! this modification is linked to the recoding with control_vector type and
! is mainly due to the fact that m=0 zeros all are on the MYSETW=NPROCM(0)
! sets , while the n=0 zeros are distributed among all the sets.

I = 1
! m=0
DO JN = 0,NSMAX
  NESPZERO(I) = NESM0G(0) + 2 + 4*JN
  I = I + 1
  NESPZERO(I) = NESM0G(0) + 3 + 4*JN
  I = I + 1
ENDDO

IF (LOUTPUT.AND.NPRINTLEV > 1) THEN
  IF (ICONF /= 0.AND.ICONF /= 2) THEN
    WRITE(UNIT=NULOUT,FMT='(''    NSPINDXG   '')')
    WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NSPINDXG(I),I=1,NSPEC2G)
  ENDIF
  ISEFRE=NSPNSUM(NSMAX)
  WRITE(UNIT=NULOUT,FMT='(''    NSPINDX    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NSPINDX(I),I=1,ISEFRE)
  WRITE(UNIT=NULOUT,FMT='(''    NVALUE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(NVALUE(I),I=1,NSPEC2)
  WRITE(UNIT=NULOUT,FMT='(''    MVALUE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(MVALUE(I),I=1,NSPEC2)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELAP',1,ZHOOK_HANDLE)
END SUBROUTINE SUELAP
