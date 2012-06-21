      SUBROUTINE SUFPSC2


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
      USE YOMDIM   , ONLY : NDGLG     ,NDGSAL   ,NDGSAG   ,NDGENG   ,
     &            NDGUNG   ,NDGUXG
      USE YOMLEG   , ONLY : RLATIG
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YOMFPG   , ONLY : RFPLA    ,NFPRGPL  ,NFPRGPG
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPLENR  ,NFPROMAG ,NFPROMAL ,
     &            NFPTBSRL
      USE YEMGEO   , ONLY : EDELY
      USE YOMCST   , ONLY : RPI
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGPART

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
!      R. El Khatib : 98-07-29 Unification SM/DM ; communicate row length
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

#include "namfpsc2.h"

!     IEMPTY,IACTIV        : number of empty/non-empty pp. rows
!     ISLBRN,IPROCN,ISMALL : index, processor and length of the smallest pp. row
!     ISLBRX,IPROCX,IBIG   : index, processor and length of the biggest pp. row
!     IMEAN  : mean size of non-empty pp. rows
!     ISTDEV : standard deviation from mean size of non-empty pp. rows
!     IFPMYBLK(i): block of the point number i.
!     IFPLENRG : global array containing rows lengths for each processor
!     ZLATIG : array of global model latitudes values, 
!              including the latitudes values of the extra-polar rows
!     IGL1,IGL2 : first and last indexes of latitudes/Y bounds of (local) model packet
!     ZGL1,ZGL2 : first and last values of latitudes/Y bounds of (local) model packet

      INTEGER IGL1(NDGSAL:NSLBR), IGL2(NDGSAL:NSLBR),IFPMYBLK(NFPRGPL)  
      REAL    ZGL1(NDGSAL:NSLBR), ZGL2(NDGSAL:NSLBR),ZLATIG(0:NDGLG+1)

      INTEGER IFPLENRG(NDGSAG:NDGENG,NPROC), INFOG(2,NPROC), IWAG(NPROC)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY ALLOCATIONS 
!              -----------------------

      ALLOCATE(NFPLENR(NDGSAL:NSLBR))
      ALLOCATE(NFPBSR (NDGSAL:NSLBR))
      WRITE(UNIT=NULOUT,FMT='(A)') ' SUFPSC2: ALLOCATIONS OF ARRAYS:'
      WRITE(NULOUT,9990) 'NFPLENR  ',SIZE(NFPLENR  ),SHAPE(NFPLENR  )
      WRITE(NULOUT,9990) 'NFPBSR   ',SIZE(NFPBSR   ),SHAPE(NFPBSR   )
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

!*       2.    FIND THE LENGTH OF EACH LOCAL OUTPUT ROW
!              ----------------------------------------

      IF (NSLBR.GT.NDGSAL) THEN ! There are more than one packet : sort points

        IF (LELAM) THEN
          CALL SUROWCT(NDGUNG,NDGUXG,1,IGL1,IGL2)
          DO JSLBR=NDGSAL,NSLBR
            ZGL1(JSLBR)=EDELY*REAL(IGL1(JSLBR)-NDGUNG)
            ZGL2(JSLBR)=EDELY*REAL(IGL2(JSLBR)-NDGUNG)
          ENDDO
        ELSE
          CALL SUROWCT(1,NDGLG,1,IGL1,IGL2)
          DO JGL=1,NDGLG
            ZLATIG(JGL)=RLATIG(JGL)
          ENDDO
          ZLATIG(0)=RPI-RLATIG(1)
          ZLATIG(NDGLG+1)=-RPI-RLATIG(NDGLG)
          DO JSLBR=NDGSAL,NSLBR
            ZGL1(JSLBR)=ZLATIG(IGL1(JSLBR))
            ZGL2(JSLBR)=ZLATIG(IGL2(JSLBR))
          ENDDO
        ENDIF

        NFPLENR(:)=0
        IFPMYBLK(:)=-999
        DO JSLBR=NDGSAL,NSLBR
          DO JJP=1,NFPRGPL
            IF (IFPMYBLK(JJP).EQ.-999) THEN
              INCR=NSLBCT(3,JSLBR)
     &         *NINT(MAX(0.,SIGN(1.,(ZGL1(JSLBR)-RFPLA(JJP))
     &         *(RFPLA(JJP)-ZGL2(JSLBR)))))
              IF (INCR.EQ.1) THEN
                NFPLENR(JSLBR)=NFPLENR(JSLBR)+1
                IFPMYBLK(JJP)=JSLBR
              ENDIF
            ENDIF
          ENDDO
        ENDDO

      ELSE ! There is only one row : all points are inside

        NFPLENR(:)=NFPRGPL

      ENDIF

!     ------------------------------------------------------------------

!*       3. STATISTICS ON THE LENGTHS OF NON-EMPTY OUTPUT ROWS
!           --------------------------------------------------

!     Preinitialisation :
      IFPLENRG(:,:)=-999

!     Fill my row lengths :
      IFPLENRG(NDGSAL:NSLBR,MYPROC)=NFPLENR(NDGSAL:NSLBR)

!     Broadcast the row lengths :
      IF (LMESSP.AND.NPROC.GT.1) THEN
        IDIMX=NDGENG-NDGSAG+1
        DO JROC=1,NPROC
          ITAG=MTAGPART+NPROC+JROC
          CALL BROADCINT(IFPLENRG(1,JROC),IDIMX,JROC,ITAG)
        ENDDO
      ENDIF

!     Number of empty and active rows ; smallest and biggest row :
      IEMPTY=0
      IACTIV=0
      IPROCN=1
      ISLBRN=NDGSAG
      ISMALL=NFPRGPG+1
      IPROCX=1
      ISLBRX=NDGSAG
      IBIG=-999
      DO JROC=1,NPROC
        DO JSLBR=NDGSAG,NDGENG
          IF (IFPLENRG(JSLBR,JROC).GE.0) THEN
            IF (IFPLENRG(JSLBR,JROC).EQ.0) THEN
              IEMPTY=IEMPTY+1
            ELSE
              IACTIV=IACTIV+1
            ENDIF
            IF (IFPLENRG(JSLBR,JROC).GT.IBIG) THEN
              IBIG=IFPLENRG(JSLBR,JROC)
              ISLBRX=JSLBR
              IPROCX=JROC
            ENDIF
            IF (IFPLENRG(JSLBR,JROC).LT.ISMALL) THEN
              ISMALL=IFPLENRG(JSLBR,JROC)
              ISLBRN=JSLBR
              IPROCN=JROC
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!     Mean length of active row : 
      IF (IACTIV.EQ.0) THEN
        IMEAN=0
      ELSE
        IMEAN=NINT(REAL(NFPRGPG)/REAL(IACTIV))
      ENDIF

!     Standart deviation : 
      IF (IACTIV.EQ.0) THEN
        ISTDEV=0
      ELSE
        ISTDEV=0
        DO JROC=1,NPROC
          DO JSLBR=NDGSAG,NDGENG
            IF (IFPLENRG(JSLBR,JROC).GT.0) THEN
              ISTDEV=ISTDEV+(IFPLENRG(JSLBR,JROC)-IMEAN)**2 
            ENDIF
          ENDDO
        ENDDO
        ZSTDEV=REAL(ISTDEV)/REAL(IACTIV)
        ISTDEV=NINT(SQRT(ZSTDEV))
      ENDIF

!     ------------------------------------------------------------------

!*       4. COMPUTES SEGMENTATION AND NUMBER OF SUB-ROWS 
!           --------------------------------------------

      NFPROMAG=IMEAN

      CALL POSNAM(NULNAM,'NAMFPSC2')
      READ(NULNAM,NAMFPSC2)

      IFPROMAL=MIN(NFPROMAG,MAXVAL(NFPLENR))
      NFPROMAL=MAX(1,IFPROMAL+1-MOD(IFPROMAL,2))

      NFPTBSRL=0
      DO JSLBR=NDGSAL,NSLBR
        IF (NFPLENR(JSLBR).GT.0) THEN
          NFPBSR(JSLBR)=(NFPLENR(JSLBR)-1)/NFPROMAL +1
          NFPTBSRL=NFPTBSRL+NFPBSR(JSLBR)
        ELSE
          NFPBSR(JSLBR)=0
        ENDIF
      ENDDO

!     Look how deep the buffers are filled
      INFOG(1,MYPROC)=NFPRGPL
      IF (NFPRGPL.NE.0) THEN
        ZINFO=100.*REAL(NFPRGPL)/REAL(NFPTBSRL*NFPROMAL)
        INFOG(2,MYPROC)=NINT(ZINFO)
      ELSE
        INFOG(2,MYPROC)=-999
      ENDIF
      IF (LMESSP.AND.NPROC.GT.1) THEN
        DO JROC=1,NPROC
          ITAG=MTAGPART+2*NPROC+JROC
          CALL BROADCINT(INFOG(1,JROC),2,JROC,ITAG)
        ENDDO
      ENDIF
      DO JROC=1,NPROC
        ZWAG=100.*INFOG(1,JROC)/NFPRGPG
        IWAG(JROC)=NINT(ZWAG)
      ENDDO

!     ------------------------------------------------------------------

!*       5.  PRINT OUT FINAL VALUES
!            ----------------------

      WRITE(UNIT=NULOUT,FMT='(A)')
     & ' SUFPSC2: GLOBAL STATISTICS FOR ALL POST-PROCESSED POINTS:'
      WRITE(UNIT=NULOUT,FMT='('' MINIMUM SIZE OF ROWS = '',I6,
     & '' INDEX = '',I4,'' PROC # '',I4)') ISMALL,ISLBRN,IPROCN   
      WRITE(UNIT=NULOUT,FMT='('' MAXIMUM SIZE OF ROWS = '',I6,
     & '' INDEX = '',I4,'' PROC # '',I4)') IBIG,ISLBRX,IPROCX 
      WRITE(UNIT=NULOUT,FMT='('' MEAN SIZE OF ROWS '',I6)') IMEAN
      WRITE(UNIT=NULOUT,FMT='('' STANDARD DEVIATION OF ROWS = '',I6)')
     & ISTDEV
      WRITE(UNIT=NULOUT,FMT='('' NUMBER OF EMPTY ROWS = '',I3)') IEMPTY
      WRITE(NULOUT,
     & '('' (PROCESSOR  NFPRGPL  WORK AMOUNT(%)  FILL-UP RATIO(%) )'')')
      WRITE(NULOUT,'('' # '',4I8)') 
     & (JROC, INFOG(1,JROC), IWAG(JROC), INFOG(2,JROC), JROC=1,NPROC)

      WRITE(NULOUT,'(A)') ' '
      WRITE(NULOUT,'('' COMMON YOMFPSC2 '')')
      WRITE(NULOUT,'('' NFPROMAG = '',I6,'' NFPROMAL = '',I6,
     &  '' NFPTBSR = '',I6)') NFPROMAG, NFPROMAL, NFPTBSRL  
      WRITE(NULOUT,'('' (JSLBR NFPLENR NFPBSR)'')')
      WRITE(NULOUT,'(3I6)')
     &   (JSLBR,NFPLENR(JSLBR),NFPBSR(JSLBR),JSLBR=NDGSAL,NSLBR)

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPSC2
