      SUBROUTINE FPSENDTOPROC1(KPROC1,KIND,KMYP,KDIML,KDIMG,KDIMX,
     &           KMARG1,KMARG2,KFIELDS,KNUMPROC,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *FPSENDTOPROC1*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT)
!                        General case where KDIMG is not necessary equal
!                         to NGPTOTG (no mapping between the model points
!                         and the points to communicate).


!     Purpose.
!     --------
!      If KIND=0:
!       Sends DM-local data PREAL(1 to KDIML,1 to KFIELDS) from the current
!       processor MYPROC to the "main" processor KPROC1. KDIML is a
!       DM-local dimension, KDIMG the DM-global dimension which is the 
!       sum of the KDIML of all processors, KDIMX is the maximum 
!       of the KDIML of all processors.
!      If KIND=1:
!       If MYPROC is different from KPROC1 nothing is done.
!       If MYPROC = KPROC1, PREAL(KMARG1+1 to KMARG1+KDIMG,1 to KFIELDS)
!        collects the data from all the processors:
!        - simple memory copy for DM-local data coming from the current
!          processor MYPROC.
!        - fetch DM-local data from all the other processors by calling
!          routine MPE_RECV. 

!**   Interface.
!     ----------
!        *CALL* *FPSENDTOPROC1(.....)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!         KPROC1     - number of the "main" processor which collects all
!                      DM-local data in a DM-global array.
!         KIND       - 0 or 1: see above.
!         KMYP       - if KIND=0, KMYP can take any value (more logical to put
!                       zero).
!                      if KIND=1 and KPROC1 different from MYPROC, KMYP has
!                       to be equal to zero.
!                      if KIND=1 and KPROC1=MYPROC, KMYP has to be equal to 1.
!         KDIML      - DM-local number of values to be sent to KPROC1.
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
!                      if KIND=0: PREAL is an input array which contains
!                       the KDIML*KFIELDS DM-local values to be sent to
!                       processor KPROC1.
!                      if KIND=1: PREAL is an input/output array.
!                       as input: PREAL(1 to KDIML, 1 to KFIELDS) contains
!                        the KDIML*KFIELDS DM-local values of the processor
!                        number KPROC1 if KPROC1=MYPROC, nothing in the 
!                        contrary.
!                       as output: PREAL(1+KMARG1 to KDIMG+KMARG1, 1 to KFIELDS)
!                        contains the KDIMG*KFIELDS DM-global values if
!                        KPROC1 = MYPROC.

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
!        K. YESSAD (APRIL 1997), after routine DIWRGRID.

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
     & PREAL(KIND*KMYP*(KMARG1+KDIMG+KMARG2)+(1-KIND)*KDIML,KFIELDS)

!     LOCAL:
      REAL ZREALTOT(KDIMG)
      REAL ZFLD(KDIMX)

!     ------------------------------------------------------------------

      IF (KIND.EQ.0) THEN

!       Send fields to output node

        IF (KDIML.GT.0) THEN
          DO JFIELD=1,KFIELDS
            ISND=KPROC1
            ILEN=KDIML
            ITAG=MTAGDISTGP+JFIELD*ISND*NPROC+MYPROC
            IF((NPROC.GT.1).AND.(NPRCIDS(ISND).NE.MYPROC))THEN
              CALL MPE_SEND(PREAL(1,JFIELD),ILEN,MREALT,NPRCIDS(ISND),
     &             ITAG,0,0,0,IERR)
              IF (IERR.LT.0) CALL ABOR1
     &             ('FPSENDTOPROC1: ERROR IN MPE_SEND')
              WRITE(NULOUT,*) 'FPSENDTOPROC1 : send gridpoint field',
     &                        ' to ',NPRCIDS(ISND),' with tag ',ITAG
            ENDIF
          ENDDO
        ENDIF

      ENDIF

      IF ((KIND.EQ.1).AND.(KPROC1.EQ.MYPROC)) THEN

!       Receive gridpoint field

        DO JFIELD=1,KFIELDS

          DO JB=1,NPROCB
            DO JA=1,NPROCA

              IRCV=(JB-1)*NPROCA+JA
              ITAG=MTAGDISTGP+JFIELD*KPROC1*NPROC+IRCV
              ILENB=KDIMX
              IF (NPRCIDS(IRCV).NE.MYPROC) THEN
                CALL MPE_RECV(ZFLD,ILENB,MREALT,NPRCIDS(IRCV),ITAG,0,0,
     &               0,ILENR,ISENDER,ITAGR,IERR)
                IF (IERR.LT.0) CALL ABOR1
     &               ('FPSENDTOPROC1: ERROR IN MPE_RECV')
                WRITE(NULOUT,*) 'FPSENDTOPROC1 : recv gridpoint field',
     &                          ' from ',ISENDER,' with tag ',ITAGR
              ELSE
                DO JJ=1,KDIML
                  ZFLD(JJ)=PREAL(JJ,JFIELD)
                ENDDO
              ENDIF

              IIL=0
              DO JJG=1,KDIMG
                IF(KNUMPROC(JJG).EQ.IRCV) THEN
                  IIL=IIL+1
                  ZREALTOT(JJG)=ZFLD(IIL)
                ENDIF
              ENDDO

            ENDDO
          ENDDO

          IDEB1=1
          IFIN1=KMARG1
          IDEB2=IFIN1+1
          IFIN2=IDEB2+KDIMG-1
          IDEB3=IFIN2+1
          IFIN3=KMARG1+KDIMG+KMARG2

          PREAL(IDEB1:IFIN1,JFIELD) = ZREALTOT(1)
          PREAL(IDEB2:IFIN2,JFIELD) = ZREALTOT(:)
          PREAL(IDEB3:IFIN3,JFIELD) = ZREALTOT(KDIMG)

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPSENDTOPROC1
