!OPTION! -pvctl noouterunroll -pvctl noouterstrip
SUBROUTINE TASKOBAD(YDGEOMETRY,YDOBSET,YDVARBC)
!****-------------------------------------------------------------------
!**** *TASKOBAD* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBAD*
!**   ---------   OR *CALL TSKSTART(.,TASKOB)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS.  
!     ----------

!     Author: Mats Hamrud 
!     Date  : 97-02-21   (from TASKOB adjoint option)

!     MODIFICATIONS
!     -------------
!     M.Hamrud      :  01-Oct-2003 CY28 Cleaning
!     Paul Burton   :  10-Sep-2004 Reproducible sat. bias parameters  
!     Sean Healy    :  14-Mar-2005 Changes for 2d operators
!     S. Saarinen   :  26-Sep-2007 Obs. group based Dr.Hook'ing in KSET-loop
!     D. Dee        :  10-Oct-2008 generalise VarBC
!     S. Saarinen   :  16-Nov-2007 Added ZTIMER to dynamically load balance the KSET-loop
!     E. Sevault    :  18-May-2009 SX9 compiler workaround : optimisations
!            "outerunroll" and "outerstrip" manually switched off to prevent
!            unexpected numerical variations. Note that this workaround may
!            be irrelevent when the source code of this subroutine is deeply re-written.
!    G. Mozdzynski  :  03-Jun-2009 VarBC reproducibility rework
!    T. Wilhelmsson :  26-Feb-2010 More VarBC reproducibility rework
!    A. Geer        :  21-Jul-2010 VarBC stuff moved to varbc module
!    A. Geer        :  05-Jan-2012 New allsky obstype / remove hardcoded obstypes
!    A. Geer        :  28-May-2012 GOM rewrite
!    C. Lupu        :  19-Nov-2014 Updates to sensors and platform lists from rttov_consts
!    A. Geer           27-Apr-2015 Pre-OOPS restructuring of observations
!    A. Geer           27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!    A. Geer           12 Oct 2015  Encapsulate observation sets
!    T. Montmerle      20 Oct 2015: Add departure_jotl, implementation of the call to the new HOPAD

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMO  , ONLY : L_TASKOBAD_USE_SORTED_TIMES
USE YOMCOCTP , ONLY : NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT,NSSMI
USE OML_MOD  , ONLY : OML_INIT_LOCK, OML_MAX_THREADS
USE YOMVAR   , ONLY : LVARBC
USE ECSORT_MIX,ONLY : KEYSORT
USE YOMMP0   , ONLY : MYPROC
USE YOMLUN   , ONLY : NULOUT
USE YOEPHY   , ONLY : YREPHY
USE GOM_MOD  , ONLY : GOM, GOM5, GOM_SET_ALL
USE GOM_PLUS,  ONLY : TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_DESTROY
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE OBSOP_SETS, ONLY : CLASS_OBSOP_SETS, TYPE_SET_INFO, LEN_SET_NAME, &
    & NUMBER_OF_SETS, SET_NAME, GET_SET_INFO
USE YOMCOSJO , ONLY : NOTVAR
!-----------------------------------------------------------------------
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(CLASS_OBSOP_SETS), INTENT(IN) :: YDOBSET
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

TYPE(TYPE_GOM_PLUS) :: YGP5    ! Trajectory
TYPE(TYPE_GOM_PLUS) :: YGP     ! Perturbation
TYPE(TYPE_SET_INFO),POINTER :: YSET

REAL(KIND=JPRB), ALLOCATABLE :: ZHOFX(:,:), ZBIAS(:,:)
REAL(KIND=JPRB) :: ZHOOK_KSET_LOOP
REAL(KIND=JPRB) :: ZHOOK_JSET
REAL(KIND=JPRB) :: TIMEF, ZT
REAL(KIND=JPRB), ALLOCATABLE, SAVE :: ZTIMER(:,:) ! Note : never released, but a small array
INTEGER(KIND=JPIM) :: ICSET,JSET
INTEGER(KIND=JPIM) :: ITHRMAX,IRET,ISETOT
LOGICAL :: LL_SFC_OP,LL_RAIN
CHARACTER(LEN=LEN_SET_NAME) :: CLOBSGRP

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------

#include "hop.intfb.h"
#include "departure_joad.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOBAD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

!        0.        Initialize job configuration
!                  ----------------------------
ISETOT=NUMBER_OF_SETS(YDOBSET)

IF (LVARBC) CALL YDVARBC%SUM_INITIALISE(ISETOT)

!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST

ITHRMAX = OML_MAX_THREADS()
IF (ALLOCATED(ZTIMER)) THEN
  IF (ITHRMAX > 1 .AND. L_TASKOBAD_USE_SORTED_TIMES) THEN
    CALL KEYSORT(IRET, ZTIMER, ISETOT, KEY=2) ! "2" := smallest time at the top
    IF(MYPROC==1)THEN
      DO JSET=1,ISETOT
        ICSET=ZTIMER(JSET,1)
        WRITE(NULOUT,'("TASKOBAD: SET=",I6," TIME=",F10.3)')ICSET,ZTIMER(JSET,2)
      ENDDO
    ENDIF
  ENDIF
ELSE
  !$ CALL OML_INIT_LOCK()
  ZT = TIMEF() ! Make sure the timer has been initialized outside the OpenMP-region
  ALLOCATE(ZTIMER(ISETOT,2))
  DO JSET=1,ISETOT
    ZTIMER(JSET,1) = JSET
    ZTIMER(JSET,2) = 0.0_JPRB
  ENDDO
ENDIF

! Initialise GOM adjoints to zero 
CALL GOM_SET_ALL(GOM, 0.0_JPRB)

CALL GSTATS(1062,0)

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP&PRIVATE(JSET,ICSET,ZT,YSET,LL_RAIN,LL_SFC_OP,ZHOOK_KSET_LOOP,ZHOOK_JSET,CLOBSGRP,YGP,YGP5,ZHOFX,ZBIAS)
DO JSET=ISETOT,1,-1
  ZT = TIMEF()
  IF (LHOOK) CALL DR_HOOK('TASKOBAD>KSET_LOOP',0,ZHOOK_KSET_LOOP)

  ICSET = ZTIMER(JSET,1)

  CLOBSGRP = SET_NAME(YDOBSET,ICSET,'TASKOBAD')
  IF (LHOOK) CALL DR_HOOK(CLOBSGRP,0,ZHOOK_JSET)

  CALL GET_SET_INFO(YDOBSET,ICSET,YSET)

  !   Create GOM+ from GOM
  LL_RAIN  = YSET%CODETYPE_SAT == NSSMI .AND. YREPHY%LERAIN
  LL_SFC_OP=ANY(YSET%OBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/)).OR. LL_RAIN

  CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP5,GOM5,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP)
  CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP,GOM,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP,&
    & GP5=YGP5,G5=GOM5,LD_AD=.TRUE.,LD_ALLOC_ONLY=.TRUE.)

  ALLOCATE(ZHOFX(YSET%LNSET,YSET%MXBDY))
  ALLOCATE(ZBIAS(YSET%LNSET,YSET%MXBDY))
  CALL DEPARTURE_JOAD(YGP5,YSET,ZHOFX)
  CALL HOP(YDGEOMETRY,YGP5,YDVARBC,YSET,ZHOFX,ZBIAS,YDGP_AD=YGP,NOTVAR=NOTVAR)
  DEALLOCATE(ZHOFX,ZBIAS)

  ! Fill GOM from GOM+
  CALL GOM_PLUS_CREATE(YDGEOMETRY%YRGEM,YGP,GOM,YSET%LNSET,YSET%MAPOMM,YSET%OBSTYPE,LL_SFC_OP,&
    & GP5=YGP5,G5=GOM5,LD_AD=.TRUE.)
  CALL GOM_PLUS_DESTROY(YGP5)
  CALL GOM_PLUS_DESTROY(YGP)

  IF (LHOOK) CALL DR_HOOK(CLOBSGRP,1,ZHOOK_JSET)
  IF (LHOOK) CALL DR_HOOK('TASKOBAD>KSET_LOOP',1,ZHOOK_KSET_LOOP)
  IF (ITHRMAX > 1 .AND. L_TASKOBAD_USE_SORTED_TIMES) THEN
    ZTIMER(JSET,2) = TIMEF() - ZT
  ENDIF


ENDDO
!$OMP END PARALLEL DO

CALL GSTATS(1062,1)
CALL GSTATS_BARRIER(756)

IF (LVARBC) CALL YDVARBC%SUM_COMPLETE(ISETOT)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TASKOBAD',1,ZHOOK_HANDLE)
END SUBROUTINE TASKOBAD
