SUBROUTINE WRPHTRAJT (KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS &
                     &,PTENTRA5 &
                     &,PTENTVD5,PTENQVD5,PTENUVD5,PTENVVD5 &
                     &,PTENTGW5,PTENUGW5,PTENVGW5 &
                     &,PTENTCO5,PTENQCO5,PTENUCO5,PTENVCO5 &
                     &,PEMTED5 ,PTRSOL5 )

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

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
USE YOMIOP   , ONLY : NPCKFT95 ,NEXPBT95
USE YOMSC2   , ONLY : NSLBR
USE YOMDPHY  , ONLY : NCSS
USE YOMTPHY  , ONLY : NLENGTT5B,TRAJPHTE ,NSTAGTT5B


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFIELDS
INTEGER_M :: KJUMP
INTEGER_M :: KPCT
INTEGER_M :: KSTA
INTEGER_M :: KSTEP


REAL_B :: PTENTRA5 (NPROMA,NFLEVG)
REAL_B :: PTENTVD5 (NPROMA,NFLEVG)
REAL_B :: PTENQVD5 (NPROMA,NFLEVG)
REAL_B :: PTENUVD5 (NPROMA,NFLEVG)
REAL_B :: PTENVVD5 (NPROMA,NFLEVG)
REAL_B :: PTENTGW5 (NPROMA,NFLEVG)
REAL_B :: PTENUGW5 (NPROMA,NFLEVG)
REAL_B :: PTENVGW5 (NPROMA,NFLEVG)
REAL_B :: PTENTCO5 (NPROMA,NFLEVG)
REAL_B :: PTENQCO5 (NPROMA,NFLEVG)
REAL_B :: PTENUCO5 (NPROMA,NFLEVG)
REAL_B :: PTENVCO5 (NPROMA,NFLEVG)

REAL_B :: PEMTED5 (NPROMA,NFLEVG+1)
REAL_B :: PTRSOL5 (NPROMA,NFLEVG+1)

REAL_B :: ZGP95  (((NPROMA*KFIELDS-1)/512+1)*512)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCKS, IJUMP, ILEN, ILENB, ILENP, ILENR,&
             &ILENRP, IPCKUNIT, IREC, ISTA, ISTAGPB, IWORDS, &
             &IZGP95, JF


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
  IF (NPCKFT95 == 1) THEN
    ISTAGPB = NSTAGTT5B(KPCT)+1+IJUMP*KFIELDS
  ELSE

!  It is assumed that TRAJPHYS data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

    IBLOCKS=IJUMP/NPROMA
    IF (IBLOCKS*NPROMA /= IJUMP)&
     &CALL ABOR1('WRPHTRAJT: INCONSISTENT WRITING OF PACKED DATA')
    IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
    ISTAGPB = NSTAGTT5B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
  ENDIF

!        1.3      UPPER AIR 3D FIELDS

  DO JF=1,NFLEVG
    CALL FILLB(IWORDS,PTENTRA5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENTVD5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENQVD5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENUVD5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENVVD5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENTGW5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENUGW5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENVGW5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENTCO5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENQCO5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENUCO5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTENVCO5 (KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  ENDDO
  DO JF=1,NFLEVG+1
    CALL FILLB(IWORDS,PEMTED5(KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
    CALL FILLB(IWORDS,PTRSOL5(KSTA,JF),TRAJPHTE(KSTEP,:)&
     &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  ENDDO


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRPHTRAJT


