SUBROUTINE SUELAP(YDDIM,YDEDIM,YDLAP,YDLEP,YDEGEO)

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
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-05-07 Cleaning i=on printouts
!      C. Fischer   : 03-04-07 Modified layout for nespzero
!      C. Fischer   : 03-09-29 Remove nvaindx (useless since Tremollet)
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!      I. Santos, I. Martinez : Mar 2010 Elliptic truncation settings, NSE0L
!      A. Mary (Mar 2013) : New structure YDLEP, allocs and full inits
!      B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YEMGEO   , ONLY : TEGEO
USE YOMLAP   , ONLY : TLAP 
USE YEMLAP   , ONLY : TLEP
USE YOMMP0   , ONLY : LOUTPUT  ,NPRINTLEV
USE YOMLUN   , ONLY : NULOUT
USE YEMDIM   , ONLY : TEDIM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
TYPE(TEDIM), INTENT(INOUT) :: YDEDIM
TYPE(TLAP),  INTENT(INOUT) :: YDLAP
TYPE(TLEP),  INTENT(INOUT) :: YDLEP
TYPE(TEGEO), INTENT(INOUT) :: YDEGEO
INTEGER(KIND=JPIM) :: I, IC, ICONF, IM, JJ, JM, JMLOC, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etrans_inq.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUELAP',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NISNAX=>YDEDIM%NISNAX, NISMAX=>YDEDIM%NISMAX, NSECPLG=>YDEDIM%NSECPLG, &
 & NSMAX=>YDDIM%NSMAX, NMSMAX=>YDDIM%NMSMAX, NUMP=>YDDIM%NUMP, &
 & NSPEC2=>YDDIM%NSPEC2, NSPEC2G=>YDDIM%NSPEC2G, &
 & EXWN=>YDEGEO%EXWN, EYWN=>YDEGEO%EYWN, NRESOL=>YDDIM%NRESOL)
!     ------------------------------------------------------------------

!*       0.    Allocate space for Laplace arrays.
!              ----------------------------------

ALLOCATE(YDLEP%NCPL2M  (0:NMSMAX))
WRITE(NULOUT,9990) 'YDLEP%NCPL2M   ',SIZE(YDLEP%NCPL2M  ),SHAPE(YDLEP%NCPL2M  )
ALLOCATE(YDLEP%NCPL4M  (0:NMSMAX))
WRITE(NULOUT,9990) 'YDLEP%NCPL4M   ',SIZE(YDLEP%NCPL4M  ),SHAPE(YDLEP%NCPL4M  )
ALLOCATE(YDLEP%NCPLM  (0:NMSMAX))
WRITE(NULOUT,9990) 'YDLEP%NCPLM    ',SIZE(YDLEP%NCPLM   ),SHAPE(YDLEP%NCPLM   )
ALLOCATE(YDLEP%NCPL2N  (0:NSMAX))
WRITE(NULOUT,9990) 'YDLEP%NCPL2N   ',SIZE(YDLEP%NCPL2N  ),SHAPE(YDLEP%NCPL2N  )
ALLOCATE(YDLEP%NCPL4N  (0:NSMAX))
WRITE(NULOUT,9990) 'YDLEP%NCPL4N   ',SIZE(YDLEP%NCPL4N  ),SHAPE(YDLEP%NCPL4N  )
ALLOCATE(YDLEP%NCPLN  (0:NSMAX))
WRITE(NULOUT,9990) 'YDLEP%NCPLN    ',SIZE(YDLEP%NCPLN   ),SHAPE(YDLEP%NCPLN   )
ALLOCATE(YDLEP%RLEPDIN(1:NSECPLG))
WRITE(NULOUT,9990) 'YDLEP%RLEPDIN  ',SIZE(YDLEP%RLEPDIN ),SHAPE(YDLEP%RLEPDIN )
ALLOCATE(YDLEP%RLEPINN(1:NSECPLG))
WRITE(NULOUT,9990) 'YDLEP%RLEPINN  ',SIZE(YDLEP%RLEPINN ),SHAPE(YDLEP%RLEPINN )
ALLOCATE(YDLEP%RLEPDIM(1:NSECPLG))
WRITE(NULOUT,9990) 'YDLEP%RLEPDIM  ',SIZE(YDLEP%RLEPDIM ),SHAPE(YDLEP%RLEPDIM )
ALLOCATE(YDLEP%RLEPINM(1:NSECPLG))
WRITE(NULOUT,9990) 'YDLEP%RLEPINM  ',SIZE(YDLEP%RLEPINM ),SHAPE(YDLEP%RLEPINM )
ALLOCATE(YDLEP%NESM0  (0:NMSMAX ))
WRITE(NULOUT,9990) 'YDLEP%NESM0    ',SIZE(YDLEP%NESM0   ),SHAPE(YDLEP%NESM0   )
ALLOCATE(YDLEP%NESM0G (0:NMSMAX ))
WRITE(NULOUT,9990) 'YDLEP%NESM0G   ',SIZE(YDLEP%NESM0G  ),SHAPE(YDLEP%NESM0G  )
ALLOCATE(YDLEP%NESPZERO(1:2*(NSMAX+1)))
WRITE(NULOUT,9990) 'YDLEP%NESPZERO ',SIZE(YDLEP%NESPZERO),SHAPE(YDLEP%NESPZERO)
ALLOCATE(YDLEP%NPME   (0:NMSMAX ))
WRITE(NULOUT,9990) 'YDLEP%NPME     ',SIZE(YDLEP%NPME    ),SHAPE(YDLEP%NPME    )
ALLOCATE(YDLEP%NPNE   (0:NSMAX ))
WRITE(NULOUT,9990) 'YDLEP%NPNE     ',SIZE(YDLEP%NPNE    ),SHAPE(YDLEP%NPNE    )
ALLOCATE(YDLEP%MVALUE   (NSPEC2G))
WRITE(NULOUT,9990) 'YDLEP%MVALUE   ',SIZE(YDLEP%MVALUE  ),SHAPE(YDLEP%MVALUE  )

9990 FORMAT(1X,'ARRAY ',A15,' ALLOCATED ',8I8)


!*       1.    Initialize Laplace space positioning.
!              -------------------------------------

!*       1.0   Initialize local values (formerly in SUEMP)
CALL ETRANS_INQ(KRESOL=NRESOL,KESM0=YDLEP%NESM0,KCPL2M=YDLEP%NCPL2M)

!*       1.1

DO JM=0,NMSMAX
  YDLEP%NCPLM (JM) = 1*(NISNAX(JM)+1)
  YDLEP%NCPL2M(JM) = 2*(NISNAX(JM)+1)
  YDLEP%NCPL4M(JM) = 4*(NISNAX(JM)+1)
ENDDO
YDLEP%NESM0G(0)=1
YDLEP%NPME(0)=1
DO JM=1,NMSMAX
  YDLEP%NESM0G(JM)=YDLEP%NESM0G(JM-1)+YDLEP%NCPL4M(JM-1)
  YDLEP%NPME  (JM)=YDLEP%NCPLM (JM-1)+YDLEP%NPME  (JM-1)
ENDDO

DO JN=0,NSMAX
  YDLEP%NCPLN (JN) = 1*(NISMAX(JN)+1)
  YDLEP%NCPL2N(JN) = 2*(NISMAX(JN)+1)
  YDLEP%NCPL4N(JN) = 4*(NISMAX(JN)+1)
ENDDO
YDLEP%NPNE(0)=1
DO JN=1,NSMAX
  YDLEP%NPNE(JN)=YDLEP%NCPLN(JN-1)+YDLEP%NPNE(JN-1)
ENDDO

ALLOCATE(YDLAP%NSE0L(NUMP))
IC=0
DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
  YDLAP%NSE0L(JMLOC)=IC
  IC=IC+NISNAX(IM)+1
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='('' YDLEP%NCPL2M,YDLEP%NCPLM'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YDLEP%NCPL2M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YDLEP%NCPLM
  WRITE(UNIT=NULOUT,FMT='('' YDLEP%NCPL2N,YDLEP%NCPLN'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YDLEP%NCPL2N
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YDLEP%NCPLN
  WRITE(UNIT=NULOUT,FMT='('' YDLEP%NPME'')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I5))')YDLEP%NPME
  WRITE(UNIT=NULOUT,FMT='('' YDLEP%NPNE'')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I5))')YDLEP%NPNE
  WRITE(UNIT=NULOUT,FMT='('' YDLEP%NESM0G'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I6))')YDLEP%NESM0G
  WRITE(UNIT=NULOUT,FMT='('' YDLEP%NCPL4M,YDLEP%NESM0'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I5))')YDLEP%NCPL4M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I5))')YDLEP%NESM0
ENDIF

!      -----------------------------------------------------------------

!*       2.    Initialize Laplacian operator and its inverse.
!              ----------------------------------------------

DO JM=0,NMSMAX
  DO JN=1,YDLEP%NCPLM(JM)-1
    YDLEP%RLEPDIM(YDLEP%NPME(JM)+JN)=-((REAL(JM,JPRB)**2)*(EXWN**2)+&
     & (REAL(JN,JPRB)**2)*(EYWN**2))  
    YDLEP%RLEPINM(YDLEP%NPME(JM)+JN)=1.0_JPRB/YDLEP%RLEPDIM(YDLEP%NPME(JM)+JN)
  ENDDO
ENDDO

DO JM=1,NMSMAX
  YDLEP%RLEPDIM(YDLEP%NPME(JM))=-(REAL(JM,JPRB)**2)*(EXWN**2)
  YDLEP%RLEPINM(YDLEP%NPME(JM))=1.0_JPRB/YDLEP%RLEPDIM(YDLEP%NPME(JM))
ENDDO
YDLEP%RLEPDIM(YDLEP%NPME(0))=0.0_JPRB
YDLEP%RLEPINM(YDLEP%NPME(0))=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / X AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YDLEP%RLEPDIM
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / X AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YDLEP%RLEPINM
ENDIF

DO JN=0,NSMAX
  DO JM=1,YDLEP%NCPLN(JN)-1
    YDLEP%RLEPDIN(YDLEP%NPNE(JN)+JM)=-((REAL(JN,JPRB)**2)*(EYWN**2)+&
     & (REAL(JM,JPRB)**2)*(EXWN**2))  
    YDLEP%RLEPINN(YDLEP%NPNE(JN)+JM)=1.0_JPRB/YDLEP%RLEPDIN(YDLEP%NPNE(JN)+JM)
  ENDDO
ENDDO

DO JN=1,NSMAX
  YDLEP%RLEPDIN(YDLEP%NPNE(JN))=-(REAL(JN,JPRB)**2)*(EYWN**2)
  YDLEP%RLEPINN(YDLEP%NPNE(JN))=1.0_JPRB/YDLEP%RLEPDIN(YDLEP%NPNE(JN))
ENDDO
YDLEP%RLEPDIN(YDLEP%NPNE(0))=0.0_JPRB
YDLEP%RLEPINN(YDLEP%NPNE(0))=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / Y AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YDLEP%RLEPDIN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / Y AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YDLEP%RLEPINN
ENDIF

!      -----------------------------------------------------------------

!*       3.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------

ICONF=NCONF/100

!     Relationship between degree of freedom and wavenumbers
!     (needed for variational)
IC=1
DO JMLOC=1,NUMP
  IM=YDLAP%MYMS(JMLOC)
  DO JN=0,YDLEP%NCPLM(IM)-1
    DO JJ=0,3
      YDLAP%NVALUE(IC+JJ)=JN
      YDLEP%MVALUE(IC+JJ)=IM
    ENDDO
    IC=IC+4
  ENDDO
ENDDO
IC=IC-1
IF (IC /= NSPEC2) THEN
  WRITE(NULOUT,*) 'PROBLEM WITH YDLAP%NVALUE, YDLEP%MVALUE CALULATIONS'
  CALL ABOR1('SUELAP : ABOR1 CALLED')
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
  YDLEP%NESPZERO(I) = YDLEP%NESM0G(0) + 2 + 4*JN
  I = I + 1
  YDLEP%NESPZERO(I) = YDLEP%NESM0G(0) + 3 + 4*JN
  I = I + 1
ENDDO

IF (LOUTPUT.AND.NPRINTLEV > 1) THEN
  IF (ICONF /= 0.AND.ICONF /= 2) THEN
  ENDIF
  WRITE(UNIT=NULOUT,FMT='(''    YDLAP%NVALUE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(YDLAP%NVALUE(I),I=1,NSPEC2)
  WRITE(UNIT=NULOUT,FMT='(''    YDLEP%MVALUE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(YDLEP%MVALUE(I),I=1,NSPEC2)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUELAP',1,ZHOOK_HANDLE)
END SUBROUTINE SUELAP
