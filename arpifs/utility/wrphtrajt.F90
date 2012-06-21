SUBROUTINE WRPHTRAJT (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS &
                     &,PTENTRA5 &
                     &,PTENTVD5,PTENQVD5,PTENUVD5,PTENVVD5 &
                     &,PTENTGW5,PTENUGW5,PTENVGW5 &
                     &,PTENTCO5,PTENQCO5,PTENUCO5,PTENVCO5 &
                     &,PDIFTQ5 ,PDIFTS5 ,PEMTED5 ,PTRSOL5 )

!**** *WRPHTRAJT* - Write out the trajectory of phys.tendencies 
!                   to work file

!     Purpose.  Write out the trajectory of phys.tendencies 
!               to work file

!**   Interface.
!     ----------
!        *CALL* *WRPHTRAJT(...)*

!        Explicit arguments :  KSTEP   - time step            (input)
!        --------------------  KPCT    - packet number        (input)
!                              KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KJUMP   - offset into gp array (input)
!                              KFIELDS - number of fields     (input)
!                              PTENTRA5 to PTRSOL5: trajectory of
!                                        phys.tendencies to be written (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. FILLB    - interface to packing routines
!     ---------- MIOWRITE - write routine from MIO package

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Marta Janiskova  *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-01-20
!        Modified : 
!        ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMIOP   , ONLY : NPCKFPH5 ,NEXPBPH5
USE YOMDPHY  , ONLY : NCSS
USE YOMTPHY  , ONLY : NLENGTT5B,TRAJPHTE
USE YOPHNC   , ONLY : LETRAJPT ,LERADSW2 ,LERADN2

!        ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KFIELDS
INTEGER_M,INTENT(IN) :: KJUMP
INTEGER_M,INTENT(IN) :: KPCT
INTEGER_M,INTENT(IN) :: KSTA
INTEGER_M,INTENT(IN) :: KSTEP
REAL_B,INTENT(IN) :: PTENTRA5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENTVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENQVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENUVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENVVD5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENTGW5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENUGW5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENVGW5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENTCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENQCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENUCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTENVCO5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PDIFTQ5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(IN) :: PDIFTS5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(IN) :: PEMTED5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(IN) :: PTRSOL5 (NPROMA,NFLEVG+1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKS, IJUMP, ILENB, IPCKUNIT, ISTAGPB, IWORDS, JF

INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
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
     &CALL ABOR1('WRPHTRAJT: INCONSISTENT WRITING OF PACKED DATA')
    IPCKUNIT = (NPROMA+NPCKFPH5-1)/NPCKFPH5
    ISTAGPB = 1+IPCKUNIT*IBLOCKS*KFIELDS
  ENDIF

!        1.3      UPPER AIR 3D FIELDS

  IF ((LERADN2.OR.LERADSW2) .AND. .NOT. LETRAJPT) THEN
    DO JF=1,NFLEVG+1
      CALL FILLB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
    ENDDO
  ELSE
    DO JF=1,NFLEVG
      CALL FILLB(IWORDS,PTENTRA5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENTVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENQVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENUVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENVVD5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENTGW5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENUGW5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENVGW5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENTCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENQCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENUCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTENVCO5 (KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
    ENDDO
    DO JF=1,NFLEVG+1
      CALL FILLB(IWORDS,PDIFTQ5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PDIFTS5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
      CALL FILLB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(:,KSTEP)&
       &,ILENB,ISTAGPB,NPCKFPH5,NEXPBPH5)
    ENDDO
  ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRPHTRAJT


