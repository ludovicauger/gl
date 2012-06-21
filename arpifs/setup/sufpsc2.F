      SUBROUTINE SUFPSC2


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NPROC
      USE YOMDIM   , ONLY : NDGSAL   ,NDGSAG   ,NDGENG   ,NDGUNG   ,
     &            NDGUXG   ,NPROMA   ,NDGLL
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR    ,NCIST    ,NCIEND   ,
     &            NSTABUF
      USE YOMFPG   , ONLY : RFPLA    ,NFPRGPL  ,NFPRGPG  ,LFPOSBUF
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPLENR  ,NFPROMAG ,NFPROMAL ,
     &            NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPINT   ,NFPSORT  ,NFPSTAP
      USE YOMMP    , ONLY : MYPROC
      USE YOMTAG   , ONLY : MTAGPART
      USE YOMGEM   , ONLY : NLOENG
      USE YOMFPC   , ONLY : LTRACEFP

#ifdef DOC

!**** *SUFPSC2*  - FULL-POS HORIZONTAL SCANNING

!     PURPOSE.
!     --------
!        TO SET UP MODULES YOMFPSC2/YOMFPSC2 WHICH CONTAINS THE CONTROL
!        PARAMETERS AND ARRAYS TO SCAN THE POST-PROCESSING BUFFERS PER ROW

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above.

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS

!     EXTERNALS.
!     ----------
!        SUFPSORT, BROADCINT, POSNAM.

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
!      R. El Khatib : 98-10-06 LFPOSBUF ; SUFPSORT ; reunification of scanning
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

#include "namfpsc2.h"

!     IEMPTY,IACTIV        : number of empty/non-empty pp. rows
!     ISLBRN,IPROCN,ISMALL : index, processor and length of the smallest pp. row
!     ISLBRX,IPROCX,IBIG   : index, processor and length of the biggest pp. row
!     IMEAN  : mean size of non-empty pp. rows
!     IFPLENRG : global array containing rows lengths for each processor

      INTEGER IFPLENRG(NDGSAG:NDGENG,NPROC), INFOG(2,NPROC), IWAG(NPROC)

      INTEGER, ALLOCATABLE :: IFPSORT(:,:), IFPSTAP(:), IPROF(:)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY ALLOCATIONS 
!              -----------------------

      ALLOCATE(NFPLENR(NDGSAL:NSLBR))
      ALLOCATE(NFPBSR (NDGSAL:NSLBR))
      WRITE(UNIT=NULOUT,FMT='(A)') ' SUFPSC2: ALLOCATIONS OF ARRAYS:'
      WRITE(NULOUT,9990) 'NFPLENR  ',SIZE(NFPLENR  ),SHAPE(NFPLENR  )
      WRITE(NULOUT,9990) 'NFPBSR   ',SIZE(NFPBSR   ),SHAPE(NFPBSR   )

!     ------------------------------------------------------------------

!*       2.    FIND THE LENGTH OF EACH LOCAL OUTPUT ROW
!              ----------------------------------------

      IF (NSLBR.EQ.NDGSAL) THEN
!       There is only one packet : all points are inside

        NFPLENR(:)=NFPRGPL

      ELSE 
!       More than 1 multitask packet in fullpos buffer

        IF (LFPOSBUF) THEN 
!         Sort and count points
          LLCOUNT=.TRUE.
          LLSORT=.FALSE.
          IFPROMA=1
          IFPTBSR=1 
          ALLOCATE(IFPSTAP(NDGSAL:NSLBR))
          ALLOCATE(IFPSORT(IFPROMA,IFPTBSR)) 
          ALLOCATE(IPROF(IFPTBSR))
          CALL SUFPSORT(RFPLA,NFPRGPL,LLCOUNT,NFPLENR,
     &     LLSORT,IFPSORT,IFPROMA,IFPSTAP,IFPTBSR,IPROF)
          DEALLOCATE(IFPSTAP)
          DEALLOCATE(IFPSORT)
          DEALLOCATE(IPROF)
        ELSE
!         Number of point is like in the model when the row is used
!         for non-lagged gridpoint computation 
          DO JJPCT=NDGSAL,NSLBR
            NFPLENR(JJPCT)=NPROMA*NSLBCT(3,JJPCT)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       3. COMPUTES SEGMENTATION 
!           ---------------------

      IF (LFPOSBUF) THEN 

!*       3.1a Statistics on the lengths of non-empty output rows

!       Preinitialisation :
        IFPLENRG(:,:)=-999

!       Fill my row lengths :
        IFPLENRG(NDGSAL:NSLBR,MYPROC)=NFPLENR(NDGSAL:NSLBR)

!       Broadcast the row lengths :
        IF (NPROC.GT.1) THEN
          IDIMX=NDGENG-NDGSAG+1
          DO JROC=1,NPROC
            ITAG=MTAGPART+NPROC+JROC
            CALL BROADCINT(IFPLENRG(NDGSAG,JROC),IDIMX,JROC,ITAG)
          ENDDO
        ENDIF

!       Number of empty and active rows ; smallest and biggest row :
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

!       Mean length of active row : 
        IF (IACTIV.EQ.0) THEN
          IMEAN=0
        ELSE
          IMEAN=NINT(REAL(NFPRGPG)/REAL(IACTIV))
        ENDIF

        WRITE(UNIT=NULOUT,FMT='(A)')
     &   ' SUFPSC2: GLOBAL STATISTICS FOR ALL POST-PROCESSED POINTS:'
        WRITE(UNIT=NULOUT,FMT='('' MINIMUM SIZE OF ROWS = '',I6,
     &   '' INDEX = '',I4,'' PROC # '',I4)') ISMALL,ISLBRN,IPROCN   
        WRITE(UNIT=NULOUT,FMT='('' MAXIMUM SIZE OF ROWS = '',I6,
     &   '' INDEX = '',I4,'' PROC # '',I4)') IBIG,ISLBRX,IPROCX 
        WRITE(UNIT=NULOUT,FMT='('' MEAN SIZE OF ROWS '',I6)') IMEAN
        WRITE(UNIT=NULOUT,FMT='('' NUMBER OF EMPTY ROWS = '',I3)') 
     &   IEMPTY

!*       3.1b Read namelist

        NFPROMAG=IMEAN
        CALL POSNAM(NULNAM,'NAMFPSC2')
        READ(NULNAM,NAMFPSC2)
        IFPROMAL=MIN(NFPROMAG,MAXVAL(NFPLENR))
        NFPROMAL=MAX(1,IFPROMAL+1-MOD(IFPROMAL,2))

      ELSE

!*       3.2 Use model-shaped buffer segmentation

        NFPROMAG=NPROMA
        NFPROMAL=NPROMA

      ENDIF

!     ------------------------------------------------------------------

!*       4. COMPUTES NUMBER OF SUB-ROWS 
!           ---------------------------

      NFPTBSRL=0
      DO JSLBR=NDGSAL,NSLBR
        IF (NFPLENR(JSLBR).GT.0) THEN
          NFPBSR(JSLBR)=(NFPLENR(JSLBR)-1)/NFPROMAL +1
          NFPTBSRL=NFPTBSRL+NFPBSR(JSLBR)
        ELSE
          NFPBSR(JSLBR)=0
        ENDIF
      ENDDO

      IF (LFPOSBUF) THEN 
!       Look how deep the buffers are filled
        INFOG(1,MYPROC)=NFPRGPL
        IF (NFPRGPL.NE.0) THEN
          ZINFO=100.*REAL(NFPRGPL)/REAL(NFPTBSRL*NFPROMAL)
          INFOG(2,MYPROC)=NINT(ZINFO)
        ELSE
          INFOG(2,MYPROC)=-999
        ENDIF
        IF (NPROC.GT.1) THEN
          DO JROC=1,NPROC
            ITAG=MTAGPART+2*NPROC+JROC
            CALL BROADCINT(INFOG(1,JROC),2,JROC,ITAG)
          ENDDO
        ENDIF
        DO JROC=1,NPROC
          ZWAG=100.*INFOG(1,JROC)/NFPRGPG
          IWAG(JROC)=NINT(ZWAG)
        ENDDO
        WRITE(NULOUT,*) 
     &   ' (PROCESSOR  NFPRGPL  WORK AMOUNT(%)  FILL-UP RATIO(%) )'
        WRITE(NULOUT,'('' # '',4I8)') 
     &   (JROC, INFOG(1,JROC), IWAG(JROC), INFOG(2,JROC), JROC=1,NPROC)
      ENDIF

!     ------------------------------------------------------------------

!*       5.  INITIALIZE CONTROL ARRAYS ON SUB-ROWS
!            -------------------------------------

!*       5.1  ALLOCATIONS

      ALLOCATE(NFPINT(NFPTBSRL,2))
      WRITE(NULOUT,9990) 'NFPINT   ',SIZE(NFPINT   ),SHAPE(NFPINT   )
      ALLOCATE(NFPSORT(NFPROMAL,NFPTBSRL))
      WRITE(NULOUT,9990) 'NFPSORT   ',SIZE(NFPSORT ),SHAPE(NFPSORT )
      ALLOCATE(NFPSTAP(NDGSAL:NSLBR))
      WRITE(NULOUT,9990) 'NFPSTAP   ',SIZE(NFPSTAP ),SHAPE(NFPSTAP )

!*       5.2  START POINTER

      NFPSTAP(NDGSAL)=0
      DO JSLBR=NDGSAL+1,NSLBR
        NFPSTAP(JSLBR)=NFPSTAP(JSLBR-1)+NFPBSR(JSLBR-1)
      ENDDO


!*       5.3  INTERLACEMENT

      IF (NSLBR.EQ.NDGSAL) THEN
!       There is only 1 model packet => put points one after the other

        NFPINT(:,1)=1
        NFPINT(:,2)=0
        DO JCOUNT=1,NFPRGPL
          IFPCT=(JCOUNT-1)/NFPROMAL+1
          IRANGE=JCOUNT-(IFPCT-1)*NFPROMAL
          NFPSORT(IRANGE,IFPCT)=JCOUNT
          NFPINT(IFPCT,2)=NFPINT(IFPCT,2)+1
        ENDDO 

      ELSE
!       Sort points

        IF (LFPOSBUF) THEN
!         Post-processing sort
          LLCOUNT=.FALSE.
          LLSORT=.TRUE.
          NFPINT(:,1)=1
          CALL SUFPSORT(RFPLA,NFPRGPL,LLCOUNT,NFPLENR,
     &     LLSORT,NFPSORT,NFPROMAL,NFPSTAP,NFPTBSRL,NFPINT(1,2))
        ELSE
!         Mimic model buffer
          NFPSORT(:,:)=-999
          INDEX=0
          IFPCT=0
          DO JJPCT=NDGSAL,NSLBR
            IF (NFPBSR(JJPCT).EQ.1) THEN
              IFPCT=IFPCT+1
              IGLST=MAX(1,NSLBCT(1,JJPCT))
              IGLEN=MIN(NDGLL,NSLBCT(2,JJPCT))
              NFPINT(IFPCT,1)=NCIST(IGLST)
              NFPINT(IFPCT,2)=NCIEND(IGLEN)
              DO JGL =IGLST, IGLEN
                IROF=NSTABUF(JGL)
                DO JLON=1,NLOENG(JGL)
                  IROF=IROF+1
                  NFPSORT(IROF,IFPCT)=INDEX+JLON
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
            ENDIF
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       6.  PRINT OUT FINAL VALUES
!            ----------------------

      WRITE(NULOUT,'(A)') ' '
      WRITE(NULOUT,'('' COMMON YOMFPSC2 '')')
      WRITE(NULOUT,'('' NFPROMAG = '',I6,'' NFPROMAL = '',I6,
     &  '' NFPTBSR = '',I6)') NFPROMAG, NFPROMAL, NFPTBSRL  
      WRITE(NULOUT,'('' (JSLBR NFPLENR NFPBSR)'')')
      WRITE(NULOUT,'(3I6)')
     &   (JSLBR,NFPLENR(JSLBR),NFPBSR(JSLBR),JSLBR=NDGSAL,NSLBR)

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' COMMON YOMFPSC2B '')')
      WRITE(NULOUT,'('' (JGL NFPSTAP) '')')
      WRITE(NULOUT,'(12(1X,''('',I4,I4,'')''))')
     &   (JSLBR,NFPSTAP(JSLBR),JSLBR=NDGSAL,NSLBR)
      WRITE(NULOUT,'('' (IFPCT NFPINT(.,1) NFPINT(.,2) ) '')')
      WRITE(NULOUT,'(5(1X,''('',I4,2I6,'')''))')
     &   (IFPCT,NFPINT(IFPCT,1),NFPINT(IFPCT,2),IFPCT=1,NFPTBSRL)
      IF (LTRACEFP) THEN
        DO JFPCT=1,NFPTBSRL
          WRITE(NULOUT,'('' JFP NFPSORT(JFP,'',I4,'')'')') JFPCT
          WRITE(NULOUT,'(18I7)') (JFP,NFPSORT(JFP,JFPCT),JFP=1,NFPROMAL)
        ENDDO
      ENDIF
! -------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUFPSC2
