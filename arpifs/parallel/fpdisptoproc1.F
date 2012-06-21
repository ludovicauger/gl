      SUBROUTINE FPDISPTOPROC1(KPROC1,KIND,KMYP,KDIML,KDIMG,KDIMX,
     &           KMARG1,KMARG2,KFIELDS,KNUMPROC,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *FPDISPTOPROC1*  - SEND OR RECEIVE GRID-POINT DATA
!                        General case where KDIMG is not necessary equal
!                         to NGPTOTG (no mapping between the model points
!                         and the points to communicate).
!                        Does the inverse operation as FPSENDTOPROC1. 

!     Purpose.
!     --------
!      If KIND=0:
!       If MYPROC is different from KPROC1 nothing is done.
!       If MYPROC = KPROC1, PREAL(KMARG1+1 to KMARG1+KDIMG,1 to KFIELDS)
!        dispatches the data to all the processors:
!        - simple memory copy for DM-local data coming from the current
!          processor MYPROC.
!        - sends DM-local data to all the other processors by calling
!          routine MPE_SEND.
!      If KIND=1:
!       Receives DM-local data PREAL(1 to KDIML,1 to KFIELDS) from the 
!       "main" processor KPROC1 to the current processor MYPROC. KDIML is a
!       DM-local dimension, KDIMG the DM-global dimension which is the 
!       sum of the KDIML of all processors, KDIMX is the maximum 
!       of the KDIML of all processors.

!**   Interface.
!     ----------
!        *CALL* *FPDISPTOPROC1(.....)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!         KPROC1     - number of the "main" processor which contains initially
!                      all DM-local data in a DM-global array.
!         KIND       - 0 or 1: see above.
!         KMYP       - if KIND=1, KMYP can take any value (more logical to put
!                       zero).
!                      if KIND=0 and KPROC1 different from MYPROC, KMYP has
!                       to be equal to zero.
!                      if KIND=0 and KPROC1=MYPROC, KMYP has to be equal to 1.
!         KDIML      - DM-local number of values to be received from KPROC1.
!         KDIMG      - DM-global dimension which is the sum of all the KDIML
!                      of all the processors.
!         KDIMX      - the highest possible value of KDIML.
!         KMARG1     - "left" margin in PREAL.
!         KMARG2     - "right" margin in PREAL.
!         KFIELDS    - number of fields to be exchanged between processors.
!         KNUMPROC   - KNUMPROC(j) is the number of the processor which 
!                      treats the DM-global point number "j".

!        INPUT/OUTPUT:
!         PREAL      - real data to be exchanged between processors.
!                      if KIND=1: PREAL is an output array which contains
!                       the KDIML*KFIELDS DM-local values to be received from 
!                       processor KPROC1.
!                      if KIND=0: PREAL is an input/output array.
!                       as input: PREAL(1+KMARG1 to KDIMG+KMARG1, 1 to KFIELDS)
!                        contains the KDIMG*KFIELDS DM-global values if
!                        KPROC1 = MYPROC.
!                       as output: PREAL(1 to KDIML, 1 to KFIELDS) contains
!                        the KDIML*KFIELDS DM-local values of the processor
!                        number KPROC1 if KPROC1=MYPROC, nothing in the 
!                        contrary.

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
      INTEGER,INTENT(IN) :: KPROC1,KIND,KMYP,KDIML,KDIMG,KDIMX
      INTEGER,INTENT(IN) :: KMARG1,KMARG2,KFIELDS
      INTEGER,INTENT(IN) :: KNUMPROC(KDIMG)
      REAL,INTENT(INOUT) :: 
     & PREAL((1-KIND)*KMYP*(KMARG1+KDIMG+KMARG2)+KIND*KDIML,KFIELDS)

!     LOCAL:
      REAL ZREALTOT(KDIMG)
      REAL ZFLD(KDIMX)

!     ------------------------------------------------------------------

      IF ((KIND.EQ.0).AND.(KPROC1.EQ.MYPROC)) THEN

!       Distribute gridpoint field

        DO JFIELD=1,KFIELDS

          IFIN1=KMARG1
          IDEB2=IFIN1+1
          IFIN2=IDEB2+KDIMG-1

          ZREALTOT(1:KDIMG) = PREAL(IDEB2:IFIN2,JFIELD)

          DO JB=1,NPROCB
            DO JA=1,NPROCA

              IIL=0
              DO JJG=1,KDIMG
                IF(KNUMPROC(JJG).EQ.MYPROC) THEN
                  IIL=IIL+1
                  ZFLD(IIL)=ZREALTOT(JJG)
                ENDIF
              ENDDO
              ILEN=IIL

              IF (ILEN.GT.0) THEN
                ISND=(JB-1)*NPROCA+JA
                ITAG=MTAGDISTGP+JFIELD*NPROC+ISND
                IF (NPRCIDS(ISND).NE.MYPROC) THEN
                  CALL MPE_SEND(ZFLD,ILEN,MREALT,NPRCIDS(ISND),
     &                 ITAG,0,0,0,IERR)
                  IF (IERR.LT.0) CALL ABOR1
     &                 ('FPDISPTOPROC1: ERROR IN MPE_SEND')
                  WRITE(NULOUT,*) 
     &                 'FPDISPTOPROC1 : send gridpoint field',
     &                 ' to ',NPRCIDS(ISND),' with tag ',ITAG
                ELSE
                  DO JJ=1,KDIML
                    PREAL(JJ,JFIELD)=ZFLD(JJ)
                  ENDDO
                ENDIF
              ENDIF

            ENDDO
          ENDDO

        ENDDO

      ENDIF

      IF (KIND.EQ.1) THEN

!       Receive field

        IF (KDIML.GT.0) THEN
          DO JFIELD=1,KFIELDS
            IRCV=KPROC1
            ITAG=MTAGDISTGP+JFIELD*NPROC+MYPROC
            IF(NPROC.GT.1)THEN
              CALL MPE_RECV(PREAL(1,JFIELD),KDIML,MREALT,NPRCIDS(IRCV),
     &             ITAG,0,0,0,ILEN,ISENDER,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1
     &             ('FPDISPTOPROC1: ERROR IN MPE_RECV')
              WRITE(NULOUT,*) 'FPDISPTOPROC1 : recv gridpoint field',
     &                        ' from ',ISENDER,' with tag ',ITAGR
              IF ( ILEN.NE.KDIML ) THEN
                CALL ABOR1
     &           ('FPDISPTOPROC1 : INVALID RECEIVE MESSAGE LENGTH')
              ENDIF
            ENDIF
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPDISPTOPROC1
