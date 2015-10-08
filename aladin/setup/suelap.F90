SUBROUTINE SUELAP(YDDIM)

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
!      A. Mary (Mar 2013) : New structure YRLEP, allocs and full inits
!      B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YEMGEO   , ONLY : YREGEO
USE YOMLAP   , ONLY : YRLAP 
USE YEMLAP   , ONLY : YRLEP
USE YOMMP0   , ONLY : LOUTPUT  ,NPRINTLEV
USE YOMLUN   , ONLY : NULOUT
USE YEMDIM   , ONLY : YREDIM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: I, IC, ICONF, IM, JJ, JM, JMLOC, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etrans_inq.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUELAP',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NISNAX=>YREDIM%NISNAX, NISMAX=>YREDIM%NISMAX, NSECPLG=>YREDIM%NSECPLG, &
 & NSMAX=>YDDIM%NSMAX, NMSMAX=>YDDIM%NMSMAX, NUMP=>YDDIM%NUMP, &
 & NSPEC2=>YDDIM%NSPEC2, NSPEC2G=>YDDIM%NSPEC2G, &
 & EXWN=>YREGEO%EXWN, EYWN=>YREGEO%EYWN, NRESOL=>YDDIM%NRESOL)
!     ------------------------------------------------------------------

!*       0.    Allocate space for Laplace arrays.
!              ----------------------------------

ALLOCATE(YRLEP)
ALLOCATE(YRLEP%NCPL2M  (0:NMSMAX))
WRITE(NULOUT,9990) 'YRLEP%NCPL2M   ',SIZE(YRLEP%NCPL2M  ),SHAPE(YRLEP%NCPL2M  )
ALLOCATE(YRLEP%NCPL4M  (0:NMSMAX))
WRITE(NULOUT,9990) 'YRLEP%NCPL4M   ',SIZE(YRLEP%NCPL4M  ),SHAPE(YRLEP%NCPL4M  )
ALLOCATE(YRLEP%NCPLM  (0:NMSMAX))
WRITE(NULOUT,9990) 'YRLEP%NCPLM    ',SIZE(YRLEP%NCPLM   ),SHAPE(YRLEP%NCPLM   )
ALLOCATE(YRLEP%NCPL2N  (0:NSMAX))
WRITE(NULOUT,9990) 'YRLEP%NCPL2N   ',SIZE(YRLEP%NCPL2N  ),SHAPE(YRLEP%NCPL2N  )
ALLOCATE(YRLEP%NCPL4N  (0:NSMAX))
WRITE(NULOUT,9990) 'YRLEP%NCPL4N   ',SIZE(YRLEP%NCPL4N  ),SHAPE(YRLEP%NCPL4N  )
ALLOCATE(YRLEP%NCPLN  (0:NSMAX))
WRITE(NULOUT,9990) 'YRLEP%NCPLN    ',SIZE(YRLEP%NCPLN   ),SHAPE(YRLEP%NCPLN   )
ALLOCATE(YRLEP%RLEPDIN(1:NSECPLG))
WRITE(NULOUT,9990) 'YRLEP%RLEPDIN  ',SIZE(YRLEP%RLEPDIN ),SHAPE(YRLEP%RLEPDIN )
ALLOCATE(YRLEP%RLEPINN(1:NSECPLG))
WRITE(NULOUT,9990) 'YRLEP%RLEPINN  ',SIZE(YRLEP%RLEPINN ),SHAPE(YRLEP%RLEPINN )
ALLOCATE(YRLEP%RLEPDIM(1:NSECPLG))
WRITE(NULOUT,9990) 'YRLEP%RLEPDIM  ',SIZE(YRLEP%RLEPDIM ),SHAPE(YRLEP%RLEPDIM )
ALLOCATE(YRLEP%RLEPINM(1:NSECPLG))
WRITE(NULOUT,9990) 'YRLEP%RLEPINM  ',SIZE(YRLEP%RLEPINM ),SHAPE(YRLEP%RLEPINM )
ALLOCATE(YRLEP%NESM0  (0:NMSMAX ))
WRITE(NULOUT,9990) 'YRLEP%NESM0    ',SIZE(YRLEP%NESM0   ),SHAPE(YRLEP%NESM0   )
ALLOCATE(YRLEP%NESM0G (0:NMSMAX ))
WRITE(NULOUT,9990) 'YRLEP%NESM0G   ',SIZE(YRLEP%NESM0G  ),SHAPE(YRLEP%NESM0G  )
ALLOCATE(YRLEP%NESPZERO(1:2*(NSMAX+1)))
WRITE(NULOUT,9990) 'YRLEP%NESPZERO ',SIZE(YRLEP%NESPZERO),SHAPE(YRLEP%NESPZERO)
ALLOCATE(YRLEP%NPME   (0:NMSMAX ))
WRITE(NULOUT,9990) 'YRLEP%NPME     ',SIZE(YRLEP%NPME    ),SHAPE(YRLEP%NPME    )
ALLOCATE(YRLEP%NPNE   (0:NSMAX ))
WRITE(NULOUT,9990) 'YRLEP%NPNE     ',SIZE(YRLEP%NPNE    ),SHAPE(YRLEP%NPNE    )
ALLOCATE(YRLEP%MVALUE   (NSPEC2G))
WRITE(NULOUT,9990) 'YRLEP%MVALUE   ',SIZE(YRLEP%MVALUE  ),SHAPE(YRLEP%MVALUE  )

9990 FORMAT(1X,'ARRAY ',A15,' ALLOCATED ',8I8)


!*       1.    Initialize Laplace space positioning.
!              -------------------------------------

!*       1.0   Initialize local values (formerly in SUEMP)
CALL ETRANS_INQ(KRESOL=NRESOL,KESM0=YRLEP%NESM0,KCPL2M=YRLEP%NCPL2M)

!*       1.1

DO JM=0,NMSMAX
  YRLEP%NCPLM (JM) = 1*(NISNAX(JM)+1)
  YRLEP%NCPL2M(JM) = 2*(NISNAX(JM)+1)
  YRLEP%NCPL4M(JM) = 4*(NISNAX(JM)+1)
ENDDO
YRLEP%NESM0G(0)=1
YRLEP%NPME(0)=1
DO JM=1,NMSMAX
  YRLEP%NESM0G(JM)=YRLEP%NESM0G(JM-1)+YRLEP%NCPL4M(JM-1)
  YRLEP%NPME  (JM)=YRLEP%NCPLM (JM-1)+YRLEP%NPME  (JM-1)
ENDDO

DO JN=0,NSMAX
  YRLEP%NCPLN (JN) = 1*(NISMAX(JN)+1)
  YRLEP%NCPL2N(JN) = 2*(NISMAX(JN)+1)
  YRLEP%NCPL4N(JN) = 4*(NISMAX(JN)+1)
ENDDO
YRLEP%NPNE(0)=1
DO JN=1,NSMAX
  YRLEP%NPNE(JN)=YRLEP%NCPLN(JN-1)+YRLEP%NPNE(JN-1)
ENDDO

ALLOCATE(YRLAP%NSE0L(NUMP))
IC=0
DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  YRLAP%NSE0L(JMLOC)=IC
  IC=IC+NISNAX(IM)+1
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='('' YRLEP%NCPL2M,YRLEP%NCPLM'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YRLEP%NCPL2M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YRLEP%NCPLM
  WRITE(UNIT=NULOUT,FMT='('' YRLEP%NCPL2N,YRLEP%NCPLN'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YRLEP%NCPL2N
  WRITE(UNIT=NULOUT,FMT='(30(1X,I3))')YRLEP%NCPLN
  WRITE(UNIT=NULOUT,FMT='('' YRLEP%NPME'')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I5))')YRLEP%NPME
  WRITE(UNIT=NULOUT,FMT='('' YRLEP%NPNE'')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I5))')YRLEP%NPNE
  WRITE(UNIT=NULOUT,FMT='('' YRLEP%NESM0G'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I6))')YRLEP%NESM0G
  WRITE(UNIT=NULOUT,FMT='('' YRLEP%NCPL4M,YRLEP%NESM0'')')
  WRITE(UNIT=NULOUT,FMT='(30(1X,I5))')YRLEP%NCPL4M
  WRITE(UNIT=NULOUT,FMT='(30(1X,I5))')YRLEP%NESM0
ENDIF

!      -----------------------------------------------------------------

!*       2.    Initialize Laplacian operator and its inverse.
!              ----------------------------------------------

DO JM=0,NMSMAX
  DO JN=1,YRLEP%NCPLM(JM)-1
    YRLEP%RLEPDIM(YRLEP%NPME(JM)+JN)=-((REAL(JM,JPRB)**2)*(EXWN**2)+&
     & (REAL(JN,JPRB)**2)*(EYWN**2))  
    YRLEP%RLEPINM(YRLEP%NPME(JM)+JN)=1.0_JPRB/YRLEP%RLEPDIM(YRLEP%NPME(JM)+JN)
  ENDDO
ENDDO

DO JM=1,NMSMAX
  YRLEP%RLEPDIM(YRLEP%NPME(JM))=-(REAL(JM,JPRB)**2)*(EXWN**2)
  YRLEP%RLEPINM(YRLEP%NPME(JM))=1.0_JPRB/YRLEP%RLEPDIM(YRLEP%NPME(JM))
ENDDO
YRLEP%RLEPDIM(YRLEP%NPME(0))=0.0_JPRB
YRLEP%RLEPINM(YRLEP%NPME(0))=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / X AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YRLEP%RLEPDIM
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / X AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YRLEP%RLEPINM
ENDIF

DO JN=0,NSMAX
  DO JM=1,YRLEP%NCPLN(JN)-1
    YRLEP%RLEPDIN(YRLEP%NPNE(JN)+JM)=-((REAL(JN,JPRB)**2)*(EYWN**2)+&
     & (REAL(JM,JPRB)**2)*(EXWN**2))  
    YRLEP%RLEPINN(YRLEP%NPNE(JN)+JM)=1.0_JPRB/YRLEP%RLEPDIN(YRLEP%NPNE(JN)+JM)
  ENDDO
ENDDO

DO JN=1,NSMAX
  YRLEP%RLEPDIN(YRLEP%NPNE(JN))=-(REAL(JN,JPRB)**2)*(EYWN**2)
  YRLEP%RLEPINN(YRLEP%NPNE(JN))=1.0_JPRB/YRLEP%RLEPDIN(YRLEP%NPNE(JN))
ENDDO
YRLEP%RLEPDIN(YRLEP%NPNE(0))=0.0_JPRB
YRLEP%RLEPINN(YRLEP%NPNE(0))=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / Y AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YRLEP%RLEPDIN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' ELLIPTIC GEOMETRY / Y AXIS'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YRLEP%RLEPINN
ENDIF

!      -----------------------------------------------------------------

!*       3.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------

ICONF=NCONF/100

!     Relationship between degree of freedom and wavenumbers
!     (needed for variational)
IC=1
DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  DO JN=0,YRLEP%NCPLM(IM)-1
    DO JJ=0,3
      YRLAP%NVALUE(IC+JJ)=JN
      YRLEP%MVALUE(IC+JJ)=IM
    ENDDO
    IC=IC+4
  ENDDO
ENDDO
IC=IC-1
IF (IC /= NSPEC2) THEN
  WRITE(NULOUT,*) 'PROBLEM WITH YRLAP%NVALUE, YRLEP%MVALUE CALULATIONS'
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
  YRLEP%NESPZERO(I) = YRLEP%NESM0G(0) + 2 + 4*JN
  I = I + 1
  YRLEP%NESPZERO(I) = YRLEP%NESM0G(0) + 3 + 4*JN
  I = I + 1
ENDDO

IF (LOUTPUT.AND.NPRINTLEV > 1) THEN
  IF (ICONF /= 0.AND.ICONF /= 2) THEN
  ENDIF
  WRITE(UNIT=NULOUT,FMT='(''    YRLAP%NVALUE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(YRLAP%NVALUE(I),I=1,NSPEC2)
  WRITE(UNIT=NULOUT,FMT='(''    YRLEP%MVALUE    '')')
  WRITE(UNIT=NULOUT,FMT='(15(1X,I7))')(YRLEP%MVALUE(I),I=1,NSPEC2)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUELAP',1,ZHOOK_HANDLE)
END SUBROUTINE SUELAP
