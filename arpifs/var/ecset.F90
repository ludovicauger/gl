SUBROUTINE ECSET(KTSLOTNO,KOBTOT,KOFFTOT)

!**** *ECSET* - PREPARATION OF THE NON-CORRELATED OBSERVATION SETS.
!****           IN THIS VERSION THE OBS SETS ARE PREPARED AND THEIR
!****           IDENTIFICATION STORED IN TABLES.

!     PURPOSE.
!     -------
!           PREPARE THE OBSERVATIONS SET  BY SET . ONE SET
!     CONTAINS UP TO NMXLEN OBSERVATIONS OF THE SAME TYPE. THE
!     PREPARATION INCLUDES THE EXTRACTION OF THE POSITION NUMBER
!     IN OBA FOR EACH OBSERVATION OF THE SET  AND STORAGE IN AN
!     AD HOC TABLE TO BE PASSED TO THE AD HOC ROUTINE TREATING THE
!     APPROPRIATE OBS TYPE ON THE APPROPRIATE PROCESSOR (DONE BY OBSV).

!**   INTERFACE.
!**   ---------
!**   *CALL* * ECSET*
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF ECSET BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.
!**         THE COMMON YOMOBSET IS AN IMPLICIT OUTPUT OF ECSET AS IT
!**         CONTAINS THE DESCRIPTION OFTHE OBS SETS.

!     EXTERNALS.  NONE
!     ----------

!     AUTHOR: JEAN PAILLEUX AND PATRICK MOLL
!     DATE  : 90-11-23

!     MODIFICATIONS
!     -------------
!        D. Vasiljevic : 91-02-10
!        M. Hamrud     : 95-09-18 New CMA format
!     E.Andersson 960201 : Incorporating Scat under SURFACEO
!     R. Randriamampianina: 97-04-17 ALADIN 3DVAR
!     E.Andersson 010207 : Fully vectorized version.
!                          Sets defined according to SAT_data_groups

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULERR   ,NULOUT
USE YOMDIMO  , ONLY : NMXSET   ,NMXLEN   ,NACTIM
USE YOMCMA   , ONLY : NMXOTP
USE YOMCT0   , ONLY : LELAM    ,NCONF
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,NSETOT   ,MMXBDY
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &         NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,&
            &         NSCATT   ,NRARAD
USE YOMANCS  , ONLY : RMDI
USE YOMDB
USE YOMCMHDR , ONLY : NARETBP  ,NARETOC
USE YOMCOSJO , ONLY : LTC
USE YOMTVRAD , ONLY : NSATGRP  ,NSATOBGRP

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBTOT,KOFFTOT,KTSLOTNO

INTEGER_M :: ITYPLIST(NMXOTP),IOTP_GRP(KOBTOT),INGRP(NMXOTP)
LOGICAL   :: LLDONE(KOBTOT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILISTLEN,ISET,ICMOCH,IOTP
INTEGER_M :: IBINTAG,ICOUNT,IREST,INSET,ISTSET,IENDSET
INTEGER_M :: ISCALE,IGRP,INSETOT,IC
INTEGER_M :: JOTP,JGRP,JOBS,JSET
INTEGER_M :: INFO, IRET
REAL_B :: ZINFO

!     -------------------------------------------------------------
!*       1. INITIALIZE
!*          ----------

!*          1.1   Initialize ODB

#include "openmp_obs.h"

CALL GETDB('ECSET', 0, IRET, INFO, 0,ZINFO,0, &
            -1, KTSLOTNO, -1, -1, -1)

IF (IRET /= KOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*) 'For timeslot=',KTSLOTNO,' expecting =',KOBTOT, &
                & ', but got =',IRET
  CALL ABORTDB('ECSET','INCONSISTENCIES FROM GETDB',IRET)
ENDIF

!*          1.2   Define the order of processing

!     This list defines the reverse order in which the sets are 
!     processed in TASKOB.
!     We want the cheapest (scat) done last and the dearest (radiances) first.
!     For some observation types the obs_operators require that certain
!     subgroups are treated separately.
!     RTTOV for example, can only do one SatID at a time.

ITYPLIST( 1)=NSCATT   ; INGRP( 1)=1
ITYPLIST( 2)=NAIREP   ; INGRP( 2)=1
ITYPLIST( 3)=NDRIBU   ; INGRP( 3)=1
ITYPLIST( 4)=NPAOB    ; INGRP( 4)=1
ITYPLIST( 5)=NSYNOP   ; INGRP( 5)=1
ITYPLIST( 6)=NSATOB   ; INGRP( 6)=NSATOBGRP
ITYPLIST( 7)=NPILOT   ; INGRP( 7)=1
ITYPLIST( 8)=NTEMP    ; INGRP( 8)=1
ITYPLIST( 9)=NSATEM   ; INGRP( 9)=NSATGRP
ITYPLIST(10)=NRARAD   ; INGRP(10)=1
ILISTLEN=10

!*          1.3   The bins are charaterized by their ObsType/Group combination
!                 These will be called BinTags in the following

ISCALE=100
DO JOBS=1,KOBTOT
  ICMOCH  = ROBSU(JOBS,MDBOCH)
  IGRP    = IBITS(ICMOCH,NARETBP,NARETOC)
  IOTP_GRP(JOBS) = IGRP*ISCALE + ROBSU(JOBS,MDBOTP)
  LLDONE(JOBS)=.FALSE.
ENDDO

!*          1.4   LELAM does not want some data to belong to sets.

IF(LELAM) THEN
  WHERE(ROBSU(1:KOBTOT,MDBTLA) == RMDI)
    IOTP_GRP(1:KOBTOT) = RMDI
    LLDONE(1:KOBTOT)=.TRUE.
  ENDWHERE
ENDIF

!     -------------------------------------------------------------
!*       2. Divide into bins. Divide bins into sets. Vectorized.
!*          ----------------------------------------------------

MLNSET(:)=NMXLEN
INSETOT=0

!*          2.1   Loop ObsTypes and Groups
!                 Count bins and numbe of data in each bin.
!                 If bin contains more than NMXLEN data it is subdivided

DO JOTP=1,ILISTLEN
  IOTP=ITYPLIST(JOTP)
  DO JGRP=1,INGRP(JOTP)
    IBINTAG = JGRP*ISCALE + IOTP

    ICOUNT=COUNT(IOTP_GRP(:) == IBINTAG)
    IF(ICOUNT == 0) CYCLE

    IF(ICOUNT <= NMXLEN) THEN
      INSET=1
      IREST=ICOUNT
    ELSE
      INSET=ICOUNT/NMXLEN
      IREST=MOD(ICOUNT,NMXLEN)
      IF(IREST /= 0) INSET=INSET+1
    ENDIF

!*          2.2   Start set number and
!                 and end set number

    ISTSET=INSETOT+1
    IENDSET=INSETOT+INSET
    INSETOT=IENDSET
    IF(INSETOT > NMXSET) THEN
      WRITE(NULERR,'(A,I10)')&
       &' TOO MANY OBSERVATION SETS, INCREASE NMXSET IN YOMOBSET',NMXSET
      CALL ABOR1('ECSET: NMXSET TOO SMALL')
    ENDIF

!*          2.3   Length of set, Type of observation in set

    IF(IREST /= 0) MLNSET(IENDSET) = IREST
    MTYPOB(ISTSET:IENDSET) = IBINTAG

!*          2.4   Record in ODB which set each obs belongs to.
!                 Create the so_called 'absolute obs number'.

    IC=0
    DO JOBS=1,KOBTOT
      IF(IOTP_GRP(JOBS) == IBINTAG) THEN
        IC=IC+1
        ISET=ISTSET+(IC-1)/NMXLEN
        ROBSU(JOBS,MDB_KSET_AT_INDEX) = ISET
        ROBSU(JOBS,MDB_ABNOB_AT_INDEX) = KOFFTOT+JOBS
        LLDONE(JOBS)=.TRUE.
      ENDIF
    ENDDO
  ENDDO
ENDDO

!     -------------------------------------------------------------
!*       3. ALMOST FINISHED
!*          ---------------

!*          3.1   Total number of sets created.

NSETOT = INSETOT
MLNSET(NSETOT+1:NMXSET)=0

!*          3.2   Check that no obs have slipped through the net.
!                 If this happens, go and check the group-definitions in
!                 suobarea.F90, and the INGRP-list above.

IF(COUNT(LLDONE) /= KOBTOT) &
  & CALL ABOR1('ECSET: NOT ALL DATA ASSIGNED TO A SET')

!*          3.3   Keep info about max number of data_items per obs, in set.
!                 Used for dimensioning in hop-routines.

DO JSET=1,NSETOT
  MMXBDY(JSET) = MAXVAL(ROBSU(1:KOBTOT,MLNK_HDR2BODY(2)),   &
  &                MASK=ROBSU(1:KOBTOT,MDB_KSET_AT_INDEX) == JSET)
ENDDO

!*          3.3   Print (in French and FORTRAN)
!
!WRITE(NULOUT,*) '  '
!WRITE(NULOUT,*) ' RESULTAT DE LA FABRICATION DES PAQUETS D OBS'
!WRITE(NULOUT,*) '  '
!DO JSET = 1 , NSETOT
!  WRITE(NULOUT,*) ' PAQUET NO ',JSET,',  TYPE NO ',MTYPOB(JSET),&
!   &',  CONTIENT ',MLNSET(JSET),' OBS','   MMXBDY(',JSET,')=',MMXBDY(JSET)
!ENDDO

!*          3.4   Close ODB

CALL PUTDB('ECSET', 0, IRET, INFO, 0,ZINFO,0)

!     -------------------------------------------------------------
!*       4. PREPARE FOR TIME CORRELATION
!*          ----------------------------

IF (NCONF/100 == 1 .AND. NACTIM > 1 .AND. LTC) CALL SETTC

RETURN
END SUBROUTINE ECSET
