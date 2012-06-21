      SUBROUTINE SUMCC(KULOUT)


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMMCC   , ONLY : N923     ,NCLIMTOT ,NCLIMR   ,NCLIGC   ,
     &            NDIFC    ,NJDCR    ,NP1      ,NP2      ,CLIMR    ,
     &            NOACOMM  ,LMCC01   ,LMCC02   ,LMCC03   ,
     &            LMCC04   ,LMCCEC   ,LMCCIEC  ,LMCC11   ,LMCC12   ,
     &            LMCC13   ,LMCC13M  ,LMCC14   ,LMCC15   ,LMCC16   ,
     &            LMCC17   ,LMCC18   ,LMCC19   ,LMCC20   ,LN923
      USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NFRCO    ,NPRINTLEV,
     &            LALLOPR
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NBDYSZ

#ifdef DOC
!**** *SUMCC* * - ROUTINE TO INITIALIZE SWITCHES FOR THE CLIMATE VERSION

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMMCC

!**   INTERFACE.
!     ----------
!        *CALL* *SUMCC(KULOUT)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMMCC

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        Michel Deque *CNRM*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-09-15
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by M. Deque     : 94-08-29 adds LMCC19 for aerosols
!        Modified by M. Deque     : 95-01-02 adds LMCC20 for soil moisture
!        Modified by M.Hamrud     : 95-02-14 removed read of namdyn,
!                                   routine now called after SUDYN
!        Modified by T. Stockdale : 95-08-24 adds LMCC04 for IFS coupling
!        Modified by D. Giard     : 97-03-13 New 923 -> LN923, N923; LMCC13M
!        Modified by P. Viterbo   : 97-10-07 New version of upcliedm
!                                       NCLIM,NCLIGC,NDIFC,NJDCR,NP1,NP2
!                                       and allocate of array CLIMR
!        Modified by T. Stockdale : 98-07-16 New updcliedm for OASIS coupling
!-----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
#include "nammcc.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      LMCC01 = .FALSE.
      LMCC02 = .FALSE.
      LMCC03 = .FALSE.
      LMCC04 = .FALSE.
      LMCC11 = .FALSE.
      LMCC12 = .FALSE.
      LMCC13 = .FALSE.
      LMCC13M= .FALSE.
      LMCC14 = .FALSE.
      LMCC15 = .FALSE.
      LMCC16 = .FALSE.
      LMCC17 = .FALSE.
      LMCC18 = .FALSE.
      LMCC19 = .FALSE.
      LMCC20 = .FALSE.
      LMCCEC = .FALSE.
      LMCCIEC= .TRUE.
      LN923  = .FALSE.
      N923 = 0
      NCLIGC=-999
      NOACOMM=2

!     1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
        IF (NCONF.EQ.923) LMCC11 = .TRUE.
      ENDIF

!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMMCC')
      READ(NULNAM,NAMMCC)

      N923 = MAX(0,MIN(6,N923))
      IF (N923 .EQ. 0) LN923 = .FALSE.
      IF (LN923) THEN
        LMCC11 = .FALSE.
        LMCC12 = .FALSE.
        LMCC13 = .FALSE.
        LMCC13M= .FALSE.
        LMCC14 = .FALSE.
        LMCC15 = .FALSE.
        LMCC16 = .FALSE.
        LMCC17 = .FALSE.
        LMCC18 = .FALSE.
        LMCC19 = .FALSE.
        LMCC20 = .FALSE.
      ENDIF

      IF (LMCCEC) THEN
        IF (LMCC04) THEN
          NCLIMTOT=3
          NCLIMR=1
          NCLIGC(1)=174
          NCLIGC(2)=139
! mock value for sea ice mask
          NCLIGC(3)=208
        ELSE
          NCLIMTOT=2
          NCLIMR=2
          NCLIGC(1)=139
          NCLIGC(2)=174
        ENDIF
        IF (LMCCIEC) THEN
          NP1=1
          NP2=2
          ITIM=2
        ELSE
          NP1=1
          NP2=NP1
          ITIM=1
        ENDIF
        IF(NCLIMR.EQ.0) THEN
          NDIFC=-999
          NJDCR=-999
        ENDIF

! Allocates the necessary space

        ALLOCATE(CLIMR(NBDYSZ,ITIM,NCLIMTOT))
        IF(NPRINTLEV.GE.1 .OR. LALLOPR)
     &   WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)")
     &   'CLIMR     ',SIZE(CLIMR   ),SHAPE(CLIMR    )
      ENDIF

!      -----------------------------------------------------------

!*       3.    PRINTS FINAL VALUES.
!              --------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMMCC '')')
      WRITE(UNIT=KULOUT,FMT='(
     &      '' LMCC01 = '',L2,'' LMCC02 = '',L2,'' LMCC03 = '',L2
     &     ,'' LMCC04 = '',L2,'' LMCCEC = '',L2,'' LMCCIEC= '',L2
     &     /'' LMCC11 = '',L2,'' LMCC12 = '',L2,'' LMCC13 = '',L2
     &     ,'' LMCC13M= '',L2,'' LMCC14 = '',L2,'' LMCC15 = '',L2
     &     /'' LMCC16 = '',L2,'' LMCC17 = '',L2,'' LMCC18 = '',L2
     &     ,'' LMCC19 = '',L2,'' LMCC20 = '',L2
     &     /'' LN923 = '',L2,'' N923 ='',I2)')
     &  LMCC01 ,LMCC02 ,LMCC03 ,LMCC04 ,LMCCEC ,LMCCIEC
     & ,LMCC11 ,LMCC12 ,LMCC13 ,LMCC13M,LMCC14 ,LMCC15
     & ,LMCC16 ,LMCC17 ,LMCC18 ,LMCC19 ,LMCC20
     & ,LN923 ,N923
!      ----------------------------------------------------------------

!*       4.    PREPARES SIGNAL FOR OCEAN COUPLER.
!              ----------------------------------

      IF((LMCC03).OR.(LMCC04))THEN
        ISTEP=INT(TSTEP)
        CALL INICOU(NSTOP,NFRCO,ISTEP)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMCC
