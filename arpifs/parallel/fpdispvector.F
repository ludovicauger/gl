      SUBROUTINE FPDISPVECTOR(KPROC1,KIND,KFIELDS,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *FPDISPVECTOR*  - SEND OR RECEIVE GRID-POINT DATA

!     Purpose.
!     --------
!      If KIND=0:
!       If MYPROC is different from KPROC1 nothing is done.
!       If MYPROC = KPROC1, PREAL(1 to KFIELDS) is sent to all the
!        other processors by calling routine MPE_SEND.
!      If KIND=1:
!       If MYPROC = KPROC1, nothing is done. 
!       If MYPROC is different from KPROC1,
!        receives DM-global data PREAL(1 to KFIELDS) from the 
!        "main" processor KPROC1 to the current processor MYPROC.

!**   Interface.
!     ----------
!        *CALL* *FPDISPVECTOR(.....)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!         KPROC1     - number of the "main" processor which contains initially
!                      data of PREAL.
!         KIND       - 0 or 1: see above.
!         KFIELDS    - number of data to be exchanged between processors.

!        INPUT/OUTPUT:
!         PREAL      - real data to be exchanged between processors.
!                      if KIND=1: PREAL is an output array which contains
!                       the KFIELDS DM-global values to be received from 
!                       processor KPROC1.
!                      if KIND=0: PREAL is an input array which
!                        contains the KFIELDS DM-global values if
!                        KPROC1 = MYPROC, nothing if KPROC1 is not MYPROC.

!        Implicit arguments :
!        --------------------
!        See #include below.

!     Externals.
!     ----------
!      Calls MPE_SEND and MPE_RECV.

!     Reference.
!     ----------
!      Documentation about distributed memory.
!      Documentation about FULL-POS.

!     Author.
!     -------
!        K. YESSAD (APRIL 1997), after routine DISGRID.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     DUMMY:
      INTEGER,INTENT(IN) :: KPROC1,KIND
      INTEGER,INTENT(IN) :: KFIELDS
      REAL,INTENT(INOUT) :: PREAL(KFIELDS)

!     ------------------------------------------------------------------

      IF ((KIND.EQ.0).AND.(KPROC1.EQ.MYPROC)) THEN

!       Distribute gridpoint field

        DO JB=1,NPROCB
          DO JA=1,NPROCA

            IF (KFIELDS.GT.0) THEN
              ISND=(JB-1)*NPROCA+JA
              ITAG=MTAGDISTGP+NPROC+ISND
              IF (NPRCIDS(ISND).NE.MYPROC) THEN
                CALL MPE_SEND(PREAL,KFIELDS,MREALT,NPRCIDS(ISND),
     &               ITAG,0,0,0,IERR)
                IF (IERR.LT.0) CALL ABOR1
     &               ('FPDISPVECTOR: ERROR IN MPE_SEND')
                WRITE(NULOUT,*) 
     &               'FPDISPVECTOR : send gridpoint field',
     &               ' to ',NPRCIDS(ISND),' with tag ',ITAG
              ENDIF
            ENDIF

          ENDDO
        ENDDO

      ENDIF

      IF ((KIND.EQ.1).AND.(KPROC1.NE.MYPROC)) THEN

!       Receive field

        IRCV=KPROC1
        ITAG=MTAGDISTGP+NPROC+MYPROC
        IF(NPROC.GT.1)THEN
          CALL MPE_RECV(PREAL,KFIELDS,MREALT,NPRCIDS(IRCV),
     &         ITAG,0,0,0,ILEN,ISENDER,ITAGR,IERR)
          IF (IERR.LT.0) CALL ABOR1
     &         ('FPDISPVECTOR: ERROR IN MPE_RECV')
          WRITE(NULOUT,*) 'FPDISPVECTOR : recv gridpoint field',
     &                    ' from ',ISENDER,' with tag ',ITAGR
          IF ( ILEN.NE.KFIELDS ) THEN
            CALL ABOR1
     &       ('FPDISPVECTOR : INVALID RECEIVE MESSAGE LENGTH')
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPDISPVECTOR
