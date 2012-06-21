SUBROUTINE SMTOV(KOBTOT,KOBTOV,KOFFTOT,KOFFTOV)

!**** *SMTOV* - Special management of TOVS for obs operators.
!****           In this version the TOVS radiance observation errors
!****           are assumed to be uncorrelated between diff satellites,
!****           also uncorrelated between land and sea.

!     Purpose.
!     -------
!           Prepare the TOVS sets. One set contains up to NMXLEN
!     TOVS of the same category. The TOVS are first sorted in different
!     categories: categories are based on the notion of
!     'Satellite data groups'. See org of obs cost function in YOMCOSJO.
!     and the data structure set up in YOMTVRAD.
!     If one category contains more than NMXLEN, the TOVS of this
!     category are sorted according to the obs time; obs time is then
!     used to split this category into different TOVS sets.
!
!**   Interface.
!**   ---------
!**   *CALL* * SMTOV *
!**         The common YOMOBA is an implicit INPUT OF SMTOV because
!**         of the different pointers needed to fetch the obs numbers.
!**         The common YOMOBSET is an implicit OUTPUT OF SMTOV as it
!**         contains the full description of sets.

!     Author: Jean Pailleux
!     Date  : 90-11-26

!     Modifications
!     -------------
!     91/06/01: Jean Pailleux  - BUG FIX ON NUMBER OF TOVS SETS
!     92/02/26: Erik Andersson - Optimisation and documentation
!     92/07/01: Erik Andersson - Make TOVS sets look like any other sets
!     95/09/15: Heikki Jarvinen- New CMA-file format
!     95/09/18: Mats Hamrud    - New CMA format
!     96/10/21: Erik Andersson - Manage TOVS usage through black list
!     97/04/17: R.Randriamampianina - ALADIN 3DVAR
!     99/06/30: Wafaa.Sadiki, Cornel.Soci - ALADIN screening
!     00/10/13: Erik Andersson - Satellite data groups
!     00/05/04: Elias Holm     - Remove obsolete cloud check
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NMXSET   ,NMXLEN
USE YOMCT0   , ONLY : LELAM
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC   ,NARETBP  ,NARETOC
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,NSETOT   ,MMXBDY
USE YOMCOCTP , ONLY : NSATEM
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMDB    , ONLY : MLNK_hdr2body,MDB_kset_AT_index,&
            &         MDB_abnob_AT_index,ROBSU    ,MDBOTP   ,&
            &         MDBOCH   ,MDBETM  ,MDBTLA
USE ECSORT   , ONLY : KEYSORT

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBTOT,KOBTOV,KOFFTOT,KOFFTOV

INTEGER_M, DIMENSION(KOBTOV) :: IINDEX,IGRPV,IOBSV,ICMNLV
REAL_B,    DIMENSION(KOBTOV) :: ZKEY

INTEGER_M :: ISATGRP,ICMOCH,ISAME, &
           & ITOVS,ITV,INLV,IRETURN,JOBS,JTOVS

#include "fcobs.h"
! -----------------------------------------------------------------

!*    1. INITIALIZE
!*       ----------
ITOVS = 0

! -----------------------------------------------------------------

!*    2. LOOP ALL OBSERVATIONS
!*       ---------------------

DO JOBS=1,KOBTOT

!*       2.1   CHECK THAT THIS OBSERVATION IS A TOVS.
!
  IF(ROBSU(JOBS,MDBOTP) /= NSATEM) CYCLE
  ITOVS = ITOVS + 1

!*       2.2   Satellite data groups have been defined in SURAD and SUOBAREA
  ICMOCH  = ROBSU(JOBS,MDBOCH)
  ISATGRP = IBITS(ICMOCH,NARETBP,NARETOC)

!*       2.3   FORM SORTING KEY: ISATGRP, TIME.
!              NO SPECIAL CARE IS TAKEN AT MIDNIGHT
  ICMNLV(ITOVS)= ROBSU(JOBS,MLNK_hdr2body(2))
  IGRPV(ITOVS)=ISATGRP
  IOBSV(ITOVS)=JOBS
  ZKEY(ITOVS)=REAL(IGRPV(ITOVS),JPRB)*1000000._JPRB+&
   &REAL(MOD((INT(ROBSU(JOBS,MDBETM))),1000000),JPRB)

ENDDO

!*       2.9   TOO MANY TOVS?
!
IF (ITOVS > KOBTOV) THEN
  WRITE(NULERR,'(1X,A,I8)')&
   &' SMTOV: TOO MANY TOVS, SOMETHING IS WRONG!, KOBTOV:',KOBTOV
  CALL ABOR1(' SMTOV: TOO MANY TOVS, SOMETHING IS WRONG')
ENDIF

! -----------------------------------------------------------------

!*    3. SORT
!*       ----

!*       3.1   SORT ALL TOVS BY ISATGRP AND TIME
!
IF (ITOVS > 0) THEN
  CALL KEYSORT(IRETURN,ZKEY,ITOVS,INDEX=IINDEX,INIT=.TRUE.,METHOD=1)
ENDIF

! -----------------------------------------------------------------

!*    4. SPLIT INTO SETS
!*       ---------------

!*       4.1   CREATE THE TOVS SETS, NOT BIGGER THAN NMXLEN.

ITV=0
ISAME=-999
DO JTOVS=1,ITOVS
  JOBS = IOBSV(IINDEX(JTOVS))
  IF (.NOT.LELAM .OR. ROBSU(JOBS, MDBTLA) /= RMDI) THEN
    INLV   =ICMNLV(IINDEX(JTOVS))
    ISATGRP=IGRPV(IINDEX(JTOVS))
    ITV=ITV+1
    IF (ITV > NMXLEN .OR. ISATGRP /= ISAME) THEN
      ITV=1
      ISAME=ISATGRP
      NSETOT = NSETOT + 1
      IF (NSETOT > NMXSET) THEN
        WRITE(NULERR,'(1X,A,2I5)')&
         &' SMTOV: TOO MANY TOVS SETS!, NSETOT,NMXSET: ',NSETOT,&
         &NMXSET
        CALL ABOR1(' SMTOV: TOO MANY TOVS SETS!')
      ENDIF
      MMXBDY(NSETOT)=0
    ENDIF
    ROBSU(JOBS,MDB_kset_AT_index) = NSETOT
    MLNSET(NSETOT) = ITV
    MTYPOB(NSETOT) = NSATEM + ISATGRP*100
    ROBSU(JOBS,MDB_abnob_AT_index) = KOFFTOT+JOBS
    MMXBDY(NSETOT)=MAX(MMXBDY(NSETOT),INLV)
  ENDIF
ENDDO

! -----------------------------------------------------------------

RETURN
END SUBROUTINE SMTOV
