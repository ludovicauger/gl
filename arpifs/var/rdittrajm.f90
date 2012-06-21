SUBROUTINE RDITTRAJM(KSTEP,KSTA,KEND,KJUMP,KPCT,KFIELDS,&
                     &PUT15,PVT15,PTT15,PSVD15,PE3Y5,&
                     &PERR5,PEGHL5,PEGHM5,PEWW5,PVORT5,PDIVT5,&
                     &PUT5L,PVT5L,PSPT15)

!**** *RDITTRAJM* - Read out the trajectory (iteration) from work file
!                   for nonhydrostatic dynamics

!     Purpose.  Read out the trajectory (iteration) from work file
!     -------   for nonhydrostatic dynamics

!**   Interface.
!     ----------
!        *CALL* *RDITTRAJM(...)*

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

!     -------

!     Externals. EMPTB - interface to packing routines
!     ---------- MIOREAD - read routine from MIO package

!     Reference.
!     ----------

!     Author.
!     -------
!        Martin Charron   CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : February 1999
!        Modified :

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
USE YOMSC2   , ONLY : NSLBR
USE YOMTIT   , ONLY : NLENIT15B,TRAJIT   ,NSTAIT15B
USE YOMIOP   , ONLY : NIOGP95  ,NPCKFT95 ,NEXPBT95


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFIELDS
INTEGER_M :: KJUMP
INTEGER_M :: KPCT
INTEGER_M :: KSTA
INTEGER_M :: KSTEP



REAL_B :: PUT15 (NPROMA,NFLEVG)
REAL_B :: PVT15 (NPROMA,NFLEVG)
REAL_B :: PTT15 (NPROMA,NFLEVG)
REAL_B :: PSVD15(NPROMA,NFLEVG)
REAL_B :: PE3Y5 (NPROMA,NFLEVG)
REAL_B :: PERR5 (NPROMA,NFLEVG)
REAL_B :: PEGHL5(NPROMA,NFLEVG)
REAL_B :: PEGHM5(NPROMA,NFLEVG)
REAL_B :: PEWW5 (NPROMA,NFLEVG)
REAL_B :: PVORT5(NPROMA,NFLEVG)
REAL_B :: PDIVT5(NPROMA,NFLEVG)
REAL_B :: PUT5L (NPROMA,NFLEVG)
REAL_B :: PVT5L (NPROMA,NFLEVG)
REAL_B :: PSPT15(NPROMA       )

!     LOCAL INTEGER SCALARS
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

ILENB   = NLENIT15B
IJUMP=KJUMP-1
IF (NPCKFT95 == 1) THEN
  ISTAGPB = NSTAIT15B(KPCT)+1+IJUMP*KFIELDS
ELSE

!  It is assumed that TRAJIT data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('RDITTRAJM: INCONSISTENT READING OF PACKED DATA')
  IPCKUNIT = (NPROMA+NPCKFT95-1)/NPCKFT95
  ISTAGPB = NSTAIT15B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
ENDIF

!        1.3      UPPER AIR 3D FIELDS

DO JF=1,NFLEVG
  CALL EMPTB(IWORDS,PUT15 (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PVT15 (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PTT15 (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PSVD15(KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PE3Y5 (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PERR5 (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PEGHL5(KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PEGHM5(KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PEWW5 (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PVORT5(KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PDIVT5(KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PUT5L (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
  CALL EMPTB(IWORDS,PVT5L (KSTA,JF),TRAJIT(KSTEP,:)&
   &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)
ENDDO

CALL EMPTB(IWORDS,PSPT15 (KSTA),TRAJIT(KSTEP,:)&
          &,ILENB,ISTAGPB,NPCKFT95,NEXPBT95)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDITTRAJM
