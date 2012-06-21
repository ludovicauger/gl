      SUBROUTINE FPDISPTOPROC2(KPROC1,KIND,KMYP,
     &           KMARG1,KMARG2,KFIELDS,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *FPDISPTOPROC2*  - SEND OR RECEIVE GRID-POINT DATA
!                        Particular case where processor exchange is made
!                        between DM-local NGPTOT data and DM-global NGPTOTG
!                        data.
!                        Does the inverse operation as FPSENDTOPROC2. 

!     Purpose.
!     --------
!      If KIND=0:
!       If MYPROC is different from KPROC1 nothing is done.
!       If MYPROC = KPROC1, PREAL(KMARG1+1 to KMARG1+NGPTOTG,1 to KFIELDS)
!        dispatches the data to all the processors:
!        - simple memory copy for DM-local data coming from the current
!          processor MYPROC.
!        - sends DM-local data to all the other processors by calling
!          routine MPE_SEND.
!      If KIND=1:
!       Receives DM-local data PREAL(1 to NGPTOT,1 to KFIELDS) from the 
!       "main" processor KPROC1 to the current processor MYPROC. NGPTOT is a
!       DM-local dimension, NGPTOTG the DM-global dimension which is the 
!       sum of the NGPTOT of all processors, NGPTOTMX is the maximum 
!       of the NGPTOT of all processors.

!**   Interface.
!     ----------
!        *CALL* *FPDISPTOPROC2(.....)*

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
!         KMARG1     - "left" margin in PREAL.
!         KMARG2     - "right" margin in PREAL.
!         KFIELDS    - number of fields to be exchanged between processors.

!        INPUT/OUTPUT:
!         PREAL      - real data to be exchanged between processors.
!                      if KIND=1: PREAL is an output array which contains
!                       the NGPTOT*KFIELDS DM-local values to be received from 
!                       processor KPROC1.
!                      if KIND=0: PREAL is an input/output array.
!                       as input: 
!                        PREAL(1+KMARG1 to NGPTOTG+KMARG1, 1 to KFIELDS)
!                        contains the NGPTOTG*KFIELDS DM-global values if
!                        KPROC1 = MYPROC.
!                       as output: PREAL(1 to NGPTOT, 1 to KFIELDS) contains
!                        the NGPTOT*KFIELDS DM-local values of the processor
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
      INTEGER,INTENT(IN) :: KPROC1,KIND,KMYP
      INTEGER,INTENT(IN) :: KMARG1,KMARG2,KFIELDS
      REAL,INTENT(INOUT) :: 
     & PREAL((1-KIND)*KMYP*(KMARG1+NGPTOTG+KMARG2)+KIND*NGPTOT,KFIELDS)

!     LOCAL:
      REAL ZREALTOT(NGPTOTG)
      REAL ZFLD(NGPTOTMX)

!     ------------------------------------------------------------------

      IF ((KIND.EQ.0).AND.(KPROC1.EQ.MYPROC)) THEN

!       Distribute gridpoint field

        DO JFIELD=1,KFIELDS

          IFIN1=KMARG1
          IDEB2=IFIN1+1
          IFIN2=IDEB2+NGPTOTG-1

          ZREALTOT(1:NGPTOTG) = PREAL(IDEB2:IFIN2,JFIELD)

          DO JB=1,NPROCB
            DO JA=1,NPROCA

              IGLOFF=NPTRFRSTLAT(JA)
              IGL1 = NFRSTLAT(JA)
              IGL2 = NLSTLAT(JA)

              IOFF=0
              IF (JA.GT.1) THEN
                IF ( NLSTLAT(JA-1).EQ.NFRSTLAT(JA) ) THEN
                  ILAST=NLSTLAT(JA-1)-1
                ELSE
                  ILAST=NLSTLAT(JA-1)
                ENDIF
                DO JGLG=NFRSTLAT(1),ILAST
                  IOFF=IOFF+NLOENG(JGLG)
                ENDDO
              ENDIF

              ILEN=0
              ILOFF=0
              DO JGL=IGL1,IGL2
                DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
                  ZFLD(ILEN+JLON)=
     &            ZREALTOT(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)
                ENDDO
                ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
                ILOFF=ILOFF+NLOENG(JGL)
              ENDDO

              IF (ILEN.GT.0) THEN
                ISND=(JB-1)*NPROCA+JA
                ITAG=MTAGDISTGP+JFIELD*NPROC+ISND
                IF (NPRCIDS(ISND).NE.MYPROC) THEN
                  CALL MPE_SEND(ZFLD,ILEN,MREALT,NPRCIDS(ISND),
     &                 ITAG,0,0,0,IERR)
                  IF (IERR.LT.0) CALL ABOR1
     &                 ('FPDISPTOPROC2: ERROR IN MPE_SEND')
                  WRITE(NULOUT,*) 
     &                 'FPDISPTOPROC2 : send gridpoint field',
     &                 ' to ',NPRCIDS(ISND),' with tag ',ITAG
                ELSE
                  DO JJ=1,NGPTOT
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

        IF (NGPTOT.GT.0) THEN
          DO JFIELD=1,KFIELDS
            IRCV=KPROC1
            ITAG=MTAGDISTGP+JFIELD*NPROC+MYPROC
            IF(NPROC.GT.1)THEN
              CALL MPE_RECV(PREAL(1,JFIELD),NGPTOT,MREALT,NPRCIDS(IRCV),
     &             ITAG,0,0,0,ILEN,ISENDER,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1
     &             ('FPDISPTOPROC2: ERROR IN MPE_RECV')
              WRITE(NULOUT,*) 'FPDISPTOPROC2 : recv gridpoint field',
     &                        ' from ',ISENDER,' with tag ',ITAGR
              IF ( ILEN.NE.NGPTOT ) THEN
                CALL ABOR1
     &           ('FPDISPTOPROC2 : INVALID RECEIVE MESSAGE LENGTH')
              ENDIF
            ENDIF
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPDISPTOPROC2
