      SUBROUTINE SUFPSC2


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSAG   ,NDGENG   ,NDGUN    ,
     &            NDGUX
      USE YOMLEG   , ONLY : RLATIG
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YOMFPG   , ONLY : RFPLA    ,NFPRGPL
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPLENR  ,NFPROMAG ,NFPROMAL ,
     &            NFPTBSRL
      USE YEMGEO   , ONLY : EDELY
      USE YOMCST   , ONLY : RPI
      USE YOMMP    , ONLY : NFRSTLOFF

#ifdef DOC

!**** *SUFPSC2*  - FULL-POS HORIZONTAL SCANNING

!     PURPOSE.
!     --------
!        TO SET UP COMMMON BLOCK YOMFPSC2 WHICH CONTAINS THE CONTROL
!        PARAMETERS AND ARRAYS TO SCAN THE POST-PROCESSING BUFFERS PER ROW

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS

!     EXTERNALS.
!     ----------
!        None
!        Called by SUBFPOS.


!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!      G. Radnoti   : 95-01-23   full pos of aladin
!      R. El Khatib : 95-11-08   initialisation of NFPROMA
!      Modified by K. YESSAD (MARCH 1997): 
!          - parallelisation of FULL-POS.
!      Modified by N. WEDI (SUMMER 1997): corrections of bugs in the DM code.
!      Modified by V. SARAVANE (OCT 1997): some optimisations.
!      Modified : ??-??-?? J.Latour ?? tidied up by M.Hamrud
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

#include "namfpsc2.h"

!     IEMPTY : number of empty pp. rows
!     ISMALL : index of the smallest pp. row
!     IBIG   : index of the biggest pp. row
!     IMEAN  : mean size of non-empty pp. rows
!     ISTDEV : standard deviation from mean size of non-empty pp. rows
!     IFPMYBLK(i): block of the point number i.

      INTEGER, ALLOCATABLE :: IGL1(:)
      INTEGER, ALLOCATABLE :: IGL2(:)
      REAL,    ALLOCATABLE :: ZGL1(:)
      REAL,    ALLOCATABLE :: ZGL2(:)
      REAL,    ALLOCATABLE :: ZLATI(:)
      INTEGER :: ISMALL(1), IBIG(1)
      INTEGER :: IALL, ISTDEVL, IDUMM, IDUMMX, ILSMAL, ILBIG
      INTEGER :: IFPMYBLK(NFPRGPL)

!     IFPLENR : Copy of NFPLENR for non empty rows (only if LMESSP=.F.)
      INTEGER, ALLOCATABLE :: IFPLENR(:)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND ALLOCATIONS. 
!              --------------------------------------------

      IF (.NOT.LMESSP) THEN
!       IGLN,IGLX: bounds of latitudes, including all extra-polar ones.
!       IGLNN,IGLXX: bounds of latitudes, including one extra-polar latitude.
!       IGLNNN,IGLXXX: bounds of latitudes without any extra-polar latitude.
!       ISLBRN,ISLBRX: bounds of numbering of NPROMA-packets.
        IGLN=NDGSAG
        IGLX=NDGENG
        ISLBRN=NDGSAG
        ISLBRX=NSLBR
        IGLNN=0
        IGLXX=NDGL+1
        IF (LELAM) THEN
          IGLNNN=NDGUN
          IGLXXX=NDGUX
        ELSE
          IGLNNN=1
          IGLXXX=NDGL
        ENDIF
!       Allocate local arrays:
        ALLOCATE(IGL1(ISLBRN:ISLBRX))
        ALLOCATE(IGL2(ISLBRN:ISLBRX))
        ALLOCATE(ZGL1(ISLBRN:ISLBRX))
        ALLOCATE(ZGL2(ISLBRN:ISLBRX))
        ALLOCATE(ZLATI(IGLNN:IGLXX))
!       used only if LMESSP=.F.
        ALLOCATE(IFPLENR(ISLBRN:ISLBRX))
      ELSE
        ISLBRN=1
        ISLBRX=NSLBR        
      ENDIF


!     Allocate global arrays local to one processor:
      ALLOCATE(NFPLENR(ISLBRN:ISLBRX))
      ALLOCATE(NFPBSR(ISLBRN:ISLBRX))
      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(UNIT=NULOUT,FMT='(A)')
     & ' SUFPSC2: ALLOCATIONS OF ARRAYS:'
      WRITE(NULOUT,9990) 'NFPLENR  ',SIZE(NFPLENR  ),SHAPE(NFPLENR  )
      WRITE(NULOUT,9990) 'NFPBSR   ',SIZE(NFPBSR   ),SHAPE(NFPBSR   )
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

!*       2.    FIND THE LENGTH OF EACH OUTPUT ROW
!              ----------------------------------

      IF( .NOT.LMESSP ) THEN

        DO JSLBR=ISLBRN,ISLBRX
          NFPLENR(JSLBR)=0
          IFPLENR(JSLBR)=0
        ENDDO

        DO JSLBR=ISLBRN,ISLBRX
          IGL1(JSLBR)=MAX(IGLNNN,NSLBCT(1,JSLBR))
          IGL2(JSLBR)=MIN(IGLXXX,NSLBCT(2,JSLBR))
        ENDDO

        DO JSLBR=ISLBRN,ISLBRX
          IF (IGL2(JSLBR).EQ.IGLXXX) THEN
            IGL2(JSLBR)=IGLXXX+1
          ENDIF
          IGL1(JSLBR)=IGL1(JSLBR)-1
        ENDDO

        IF (LELAM) THEN
          DO JSLBR=ISLBRN,ISLBRX
            ZGL1(JSLBR)=EDELY*REAL(IGL1(JSLBR)-IGLNNN)
            ZGL2(JSLBR)=EDELY*REAL(IGL2(JSLBR)-IGLNNN)
          ENDDO
        ELSE
          DO JGL=IGLNNN,IGLXXX
            ZLATI(JGL)=RLATIG(NFRSTLOFF+JGL)
          ENDDO

          ZLATI(0)=RPI-RLATIG(1)
          ZLATI(NDGL+1)=-RPI-RLATIG(NDGL)

          DO JSLBR=ISLBRN,ISLBRX
            ZGL1(JSLBR)=ZLATI(IGL1(JSLBR))
            ZGL2(JSLBR)=ZLATI(IGL2(JSLBR))
          ENDDO
        ENDIF

        IFPMYBLK=-999
        DO JSLBR=ISLBRN,ISLBRX
          DO JJP=1,NFPRGPL
            IF (IFPMYBLK(JJP).EQ.-999) THEN
              INCR=NSLBCT(3,JSLBR)
     &         *NINT(MAX(0.,SIGN(1.,(ZGL1(JSLBR)-RFPLA(JJP))
     &         *(RFPLA(JJP)-ZGL2(JSLBR)))))
              IF (INCR.EQ.1) THEN
                NFPLENR(JSLBR)=NFPLENR(JSLBR)+INCR
                IFPMYBLK(JJP)=JSLBR
              ENDIF
            ENDIF
          ENDDO
        ENDDO

        DEALLOCATE(IGL1)
        DEALLOCATE(IGL2)
        DEALLOCATE(ZGL1)
        DEALLOCATE(ZGL2)
        DEALLOCATE(ZLATI)
          
      ELSE

        DO JSLBR=ISLBRN,ISLBRX
          NFPLENR(JSLBR)=NFPRGPL
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       3. STATISTICS ON THE LENGTHS OF NON-EMPTY OUTPUT ROWS
!           --------------------------------------------------

!         The case lmessp=.T. is trivial : NFPLENR = constant

      IALL=ISLBRX-ISLBRN+1

      IF(.NOT.LMESSP) THEN

        IEMPTY=0
        IMEAN=0
        ISTDEV=0
        DO JSLBR=ISLBRN,ISLBRX
          IMEAN=IMEAN+NFPLENR(JSLBR)
        ENDDO

        IDUMM=ISLBRN
        DO JSLBR=ISLBRN,ISLBRX
          IF (NFPLENR(JSLBR).EQ.0) THEN
            IEMPTY=IEMPTY+1
          ELSE
            IFPLENR(IDUMM)=NFPLENR(JSLBR)
            IDUMM=IDUMM+1
          ENDIF
        ENDDO
        IDUMMX=IDUMM-1

!     Compute mean value

        IMEAN=NINT(REAL(IMEAN)/REAL(IALL-IEMPTY))
        ISMALL=MINLOC(NFPLENR)-1+ISLBRN
        IBIG=MAXLOC(NFPLENR)-1+ISLBRN
        ILSMAL=ISMALL(1)
        ILBIG=IBIG(1)

        DO JSLBR=ISLBRN,IDUMMX
          ISTDEVL=IFPLENR(JSLBR)-IMEAN
          ISTDEV=ISTDEV+ISTDEVL*ISTDEVL
        ENDDO
        ZSTDEV=REAL(ISTDEV)/REAL(IALL-IEMPTY)
        ISTDEV=NINT(SQRT(ZSTDEV))
        DEALLOCATE(IFPLENR)
      ELSE

!     message passing, distributed memory
 
        ILSMAL=ISLBRN
        ILBIG=ISLBRN
        IMEAN=NFPLENR(ISLBRN)
        ISTDEV=0
        IF (NFPRGPL .EQ. 0) THEN
          IEMPTY=IALL
        ELSE
          IEMPTY=0
        ENDIF   
                     
      ENDIF

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      IF (LMESSP) THEN
        WRITE(UNIT=NULOUT,FMT='(A)') 
     &   ' SUFPSC2: LOCAL STATISTICS FOR THE CURRENT PROCESSOR:'
      ELSE
        WRITE(UNIT=NULOUT,FMT='(A)')
     &   ' SUFPSC2: GLOBAL STATISTICS FOR ALL POST-PROCESSED POINTS:'
      ENDIF
      WRITE(UNIT=NULOUT,FMT='(A,I6,A,I4)')
     & ' * MINIMUM SIZE OF FULL-POS ROWS= ',NFPLENR(ILSMAL),
     & '; INDEX=',ILSMAL
      WRITE(UNIT=NULOUT,FMT='(A,I6,A,I4)')
     & ' * MAXIMUM SIZE OF FULL-POS ROWS= ',NFPLENR(ILBIG),
     & '; INDEX=',ILBIG
      WRITE(UNIT=NULOUT,FMT='(A,I6)')
     & ' * MEAN SIZE OF FULL-POS ROWS= ',IMEAN
      WRITE(UNIT=NULOUT,FMT='(A,I6)')
     & ' * STANDARD DEVIATION FOR SIZE OF FULL-POS ROWS= ',ISTDEV
      WRITE(UNIT=NULOUT,FMT='(A,I3)')
     & ' * NUMBER OF EMPTY FULL-POS ROWS= ',IEMPTY

!     ------------------------------------------------------------------

!*       4. COMPUTES NFPROMA, NFPROMAL AND SOME OTHER QUANTITIES 
!           ----------------------------------------------------

      NFPROMAG=IMEAN
      NFPROMAL=IMEAN
      CALL POSNAM(NULNAM,'NAMFPSC2')
      READ(NULNAM,NAMFPSC2)
      NFPROMAL=MIN(NFPROMAG,NFPLENR(IBIG(1)))
      NFPROMAL=NFPROMAL+1-MOD(NFPROMAL,2)

!     if NFPROMAL = 0 we are in trouble !

      DO JSLBR=ISLBRN,ISLBRX
        NFPBSR(JSLBR)=NFPLENR(JSLBR)/NFPROMAL
        IF (NFPBSR(JSLBR)*NFPROMAL .NE. NFPLENR(JSLBR)) THEN
          NFPBSR(JSLBR)=NFPBSR(JSLBR)+1
        ENDIF
      ENDDO

!     if NFPBSR = 0 we are in trouble !

      NFPTBSRL=0
      DO JSLBR=ISLBRN,ISLBRX
        NFPTBSRL=NFPTBSRL+NFPBSR(JSLBR)
      ENDDO
      IF (NFPTBSRL.EQ.0) THEN
        ZRATIO=100.
      ELSE
        ZRATIO=100.*REAL(NFPRGPL)/REAL(NFPTBSRL*NFPROMAL)
      ENDIF

!     ------------------------------------------------------------------

!*       5.  PRINT OUT FINAL VALUES
!            ----------------------

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' COMMON YOMFPSC2 '')')
      WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-GLOBAL VARIABLES:'
      WRITE(UNIT=NULOUT,FMT='(A,I6)') '   NFPROMAG = ',NFPROMAG
      WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-LOCAL VARIABLES:'
      WRITE(UNIT=NULOUT,FMT='(A,I6,A,I6)') '   NFPROMAL = ',NFPROMAL,
     &                                     ' ; NFPTBSRL = ',NFPTBSRL
      WRITE(NULOUT,'(''   POST-PROCESSING BUFFERS ARE FILLED UP TO '',
     &      F4.1,'' % '')') ZRATIO
      WRITE(NULOUT,'(''   (JSLBR NFPLENR NFPBSR)'')')
      WRITE(NULOUT,'(''   '',3I6)')
     &   (JSLBR,NFPLENR(JSLBR),NFPBSR(JSLBR),JSLBR=ISLBRN,ISLBRX)

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPSC2
