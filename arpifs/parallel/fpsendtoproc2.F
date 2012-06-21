      SUBROUTINE FPSENDTOPROC2(KPROC1,KIND,KMYP,
     &           KMARG1,KMARG2,KFIELDS,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *FPSENDTOPROC2*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT)
!                        Particular case where processor exchange is made
!                        between DM-local NGPTOT data and DM-global NGPTOTG
!                        data.


!     Purpose.
!     --------
!      If KIND=0:
!       Sends DM-local data PREAL(1 to NGPTOT,1 to KFIELDS) from the current
!       processor MYPROC to the "main" processor KPROC1. NGPTOT is a
!       DM-local dimension, NGPTOTG the DM-global dimension which is the 
!       sum of the NGPTOT of all processors, NGPTOTMX is the maximum 
!       of the NGPTOT of all processors.
!      If KIND=1:
!       If MYPROC is different from KPROC1 nothing is done.
!       If MYPROC = KPROC1, PREAL(KMARG1+1 to KMARG1+NGPTOTG,1 to KFIELDS)
!        collects the data from all the processors:
!        - simple memory copy for DM-local data coming from the current
!          processor MYPROC.
!        - fetch DM-local data from all the other processors by calling
!          routine MPE_RECV. 

!**   Interface.
!     ----------
!        *CALL* *FPSENDTOPROC2(.....)*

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
!         KMARG1     - "left" margin in PREAL.
!         KMARG2     - "right" margin in PREAL.
!         KFIELDS    - number of fields to be exchanged between processors.

!        INPUT/OUTPUT:
!         PREAL      - real data to be exchanged between processors.
!                      if KIND=0: PREAL is an input array which contains
!                       the NGPTOT*KFIELDS DM-local values to be sent to
!                       processor KPROC1.
!                      if KIND=1: PREAL is an input/output array.
!                       as input: PREAL(1 to NGPTOT, 1 to KFIELDS) contains
!                        the NGPTOT*KFIELDS DM-local values of the processor
!                        number KPROC1 if KPROC1=MYPROC, nothing in the 
!                        contrary.
!                       as output: 
!                        PREAL(1+KMARG1 to NGPTOTG+KMARG1, 1 to KFIELDS)
!                        contains the NGPTOTG*KFIELDS DM-global values if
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
      INTEGER,INTENT(IN) :: KPROC1,KIND,KMYP
      INTEGER,INTENT(IN) :: KMARG1,KMARG2,KFIELDS
      REAL,INTENT(INOUT) :: 
     & PREAL(KIND*KMYP*(KMARG1+NGPTOTG+KMARG2)+(1-KIND)*NGPTOT,KFIELDS)

!     LOCAL:
      REAL ZREALTOT(NGPTOTG)
      REAL ZFLD(NGPTOTMX)

!     ------------------------------------------------------------------

      IF (KIND.EQ.0) THEN

!       Send fields to output node

        IF (NGPTOT.GT.0) THEN
          DO JFIELD=1,KFIELDS
            ISND=KPROC1
            ILEN=NGPTOT
            ITAG=MTAGDISTGP+JFIELD*ISND*NPROC+MYPROC
            IF((NPROC.GT.1).AND.(NPRCIDS(ISND).NE.MYPROC))THEN
              CALL MPE_SEND(PREAL(1,JFIELD),ILEN,MREALT,NPRCIDS(ISND),
     &             ITAG,0,0,0,IERR)
              IF (IERR.LT.0) CALL ABOR1
     &             ('FPSENDTOPROC2: ERROR IN MPE_SEND')
              WRITE(NULOUT,*) 'FPSENDTOPROC2 : send gridpoint field',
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
              ILENB=NGPTOTMX
              IF (NPRCIDS(IRCV).NE.MYPROC) THEN
                CALL MPE_RECV(ZFLD,ILENB,MREALT,NPRCIDS(IRCV),ITAG,0,0,
     &               0,ILENR,ISENDER,ITAGR,IERR)
                IF (IERR.LT.0) CALL ABOR1
     &               ('FPSENDTOPROC2: ERROR IN MPE_RECV')
                WRITE(NULOUT,*) 'FPSENDTOPROC2 : recv gridpoint field',
     &                          ' from ',ISENDER,' with tag ',ITAGR
              ELSE
                DO JJ=1,NGPTOT
                  ZFLD(JJ)=PREAL(JJ,JFIELD)
                ENDDO
              ENDIF

              IGLOFF=NPTRFRSTLAT(JA)
              IGL1  = NFRSTLAT(JA)
              IGL2  = NLSTLAT(JA)
              IOFF=0
              IF (JA.GT.1) THEN
                IF (NLSTLAT(JA-1).EQ.NFRSTLAT(JA)) THEN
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
                  ZREALTOT(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=
     &                 ZFLD(ILEN+JLON)
                ENDDO
                ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
                ILOFF=ILOFF + NLOENG(JGL)
              ENDDO

            ENDDO
          ENDDO

          IDEB1=1
          IFIN1=KMARG1
          IDEB2=IFIN1+1
          IFIN2=IDEB2+NGPTOTG-1
          IDEB3=IFIN2+1
          IFIN3=KMARG1+NGPTOTG+KMARG2

          PREAL(IDEB1:IFIN1,JFIELD) = ZREALTOT(1)
          PREAL(IDEB2:IFIN2,JFIELD) = ZREALTOT(:)
          PREAL(IDEB3:IFIN3,JFIELD) = ZREALTOT(NGPTOTG)

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPSENDTOPROC2
