SUBROUTINE RDPHTRAJT (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,&
 & PTENTRA5,&
 & PTENTVD5,PTENQVD5,PTENUVD5,PTENVVD5,&
 & PTENTGW5,PTENUGW5,PTENVGW5,&
 & PTENTCO5,PTENQCO5,PTENUCO5,PTENVCO5,&
 & PDIFTQ5 ,PDIFTS5 ,PEMTED5 ,PTRSOL5 )  

!**** *RDPHTRAJT* - Read out the trajectory of phys.tendencies 
!                   to work file

!     Purpose.  Read out the trajectory of phys.tendencies 
!               to work file

!**   Interface.
!     ----------
!        *CALL* *RDPHTRAJT(...)*

!        Explicit arguments :  KSTEP   - time step            (input)
!        --------------------  KPCT    - packet number        (input)
!                              KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KJUMP   - offset into gp array (input)
!                              KFIELDS - number of fields     (input)
!                              PTENTRA5 to PTRSOL5: the phys.tendencies
!                                        read on file         (output)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     -------

!     Externals. EMPTB - interface to packing routines
!     ---------- MIOREAD - read routine from MIO packag

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Marta Janiskova  *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-01-21
!        Modified : 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMIOP   , ONLY : NPCKFPH5 ,NEXPBPH5
USE YOMTPHY  , ONLY : NLENGTT5B,TRAJPHTE
USE YOPHNC   , ONLY : LETRAJPT ,LERADSW2 ,LERADN2

!        --------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KJUMP 
INTEGER(KIND=JPIM)               :: KPCT ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENTRA5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENTVD5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENQVD5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENUVD5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENVVD5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENTGW5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENUGW5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENVGW5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENTCO5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENQCO5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENUCO5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENVCO5(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFTQ5(NPROMA,NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFTS5(NPROMA,NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEMTED5(NPROMA,NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRSOL5(NPROMA,NFLEVG+1) 
! * OUTPUT:
INTEGER(KIND=JPIM) :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, ISTAGPB, IWORDS, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "emptb.h"
END INTERFACE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IF (LHOOK) CALL DR_HOOK('RDPHTRAJT',0,ZHOOK_HANDLE)
IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

ILENB   = NLENGTT5B
IJUMP=KJUMP-1
IF (NPCKFPH5 == 1) THEN
  ISTAGPB = 1+IJUMP*KFIELDS
ELSE

!  It is assumed that TRAJPHYS data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   & CALL ABOR1('RDPHTRAJT: INCONSISTENT READING OF PACKED DATA')  
  IPCKUNIT = (NPROMA+NPCKFPH5-1)/NPCKFPH5
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
ENDIF

!        1.3      UPPER AIR 3D FIELDS

IF ((LERADN2.OR.LERADSW2) .AND. .NOT. LETRAJPT) THEN
  DO JF=1,NFLEVG+1
    CALL EMPTB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
  ENDDO 
ELSE
  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PTENTRA5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENTVD5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENQVD5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENUVD5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENVVD5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENTGW5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENUGW5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENVGW5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENTCO5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENQCO5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENUCO5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTENVCO5 (KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
  ENDDO
  DO JF=1,NFLEVG+1
    CALL EMPTB(IWORDS,PDIFTQ5(KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PDIFTS5(KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
    CALL EMPTB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(:,KSTEP),&
     & ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)  
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDPHTRAJT',1,ZHOOK_HANDLE)
END SUBROUTINE RDPHTRAJT

