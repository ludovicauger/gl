SUBROUTINE RDPHTRAJT (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS &
                     &,PTENTRA5 &
                     &,PTENTVD5,PTENQVD5,PTENUVD5,PTENVVD5 &
                     &,PTENTGW5,PTENUGW5,PTENVGW5 &
                     &,PTENTCO5,PTENQCO5,PTENUCO5,PTENVCO5 &
                     &,PDIFTQ5 ,PDIFTS5 ,PEMTED5 ,PTRSOL5 )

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
!        --------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMIOP   , ONLY : NPCKFPH5 ,NEXPBPH5
USE YOMDPHY  , ONLY : NCSS
USE YOMTPHY  , ONLY : NLENGTT5B,TRAJPHTE
USE YOPHNC   , ONLY : LETRAJPT ,LERADSW2 ,LERADN2

!        --------------------------------------------------------------------

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KFIELDS
INTEGER_M,INTENT(IN) :: KJUMP
INTEGER_M,INTENT(IN) :: KPCT
INTEGER_M,INTENT(IN) :: KSTA
INTEGER_M,INTENT(IN) :: KSTEP

! * OUTPUT:
REAL_B,INTENT(OUT) :: PTENTRA5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENTVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENQVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENUVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENVVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENTGW5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENUGW5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENVGW5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENTCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENQCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENUCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTENVCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PDIFTQ5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(OUT) :: PDIFTS5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(OUT) :: PEMTED5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(OUT) :: PTRSOL5 (NPROMA,NFLEVG+1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, ISTAGPB, IWORDS, JF


INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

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
     &CALL ABOR1('RDPHTRAJT: INCONSISTENT READING OF PACKED DATA')
    IPCKUNIT = (NPROMA+NPCKFPH5-1)/NPCKFPH5
    ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
  ENDIF


!        1.3      UPPER AIR 3D FIELDS

  IF ((LERADN2.OR.LERADSW2) .AND. .NOT. LETRAJPT) THEN
    DO JF=1,NFLEVG+1
      CALL EMPTB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
    ENDDO 
  ELSE
    DO JF=1,NFLEVG
      CALL EMPTB(IWORDS,PTENTRA5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENTVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENQVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENUVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENVVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENTGW5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENUGW5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENVGW5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENTCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENQCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENUCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTENVCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
    ENDDO
    DO JF=1,NFLEVG+1
      CALL EMPTB(IWORDS,PDIFTQ5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PDIFTS5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL EMPTB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDPHTRAJT


