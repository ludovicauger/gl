      SUBROUTINE FPAERO(KFLD,KADFLD,KAFPB,KST,KEND,PROW,PW,PBUF,KL0,
     &                  KFLDMAX,KFPROMA,KFLDBUF,
     &                  KPKTBUF)

#ifdef DOC

!**** *FPAERO*  - FULL-POS 12-points horizontal interpolator for aeronautic jet 

!                  Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        Performs 12-points interpolations for each point of a row and
!        for jet pressure.
!        Should any surrounding point be missing, then the nearest "non-missing"
!        point is chosen instead of any interpolation. 
!        Should all surrounding points be missing, then the resulting point is 
!        considered to be missing as well(value = 0.)
!        Jet pressure should remain positive (in case of too contrasted input 
!        field)
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16


!**   INTERFACE.
!     ----------
!       *CALL* *FPAERO*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFLD,KADFLD,KFLDMAX,KFLDBUF,KPKTBUF are DM-global.
!        Variables KAFPB,KST,KEND,PROW,PW,PBUF,KL0,KFPROMA are DM-local.

!        INPUT:
!         KFLD   : field index in output row.
!         KADFLD : field index in input buffer.
!         KAFPB  : horizontal dimension of a field in the buffer.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         PW     : weights for interpolations.
!         PBUF   : buffer which contain the fields to interpolate.
!         KL0    : index of the four western point (numbered 13, 7, 9, 15)
!                  of the 16 points interpolation grid.
!         KFLDMAX: maximum number of fields in row.
!         KFPROMA: length of the output row.
!         KFLDBUF: number of fields in buffer.
!         KPKTBUF: number of packets in buffer
!                  (necessary equal to 1 if distributed memory).

!        OUTPUT:
!         PROW   : interpolated field.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        12-points interpolation

!     EXTERNALS.
!     ----------
!      None.
!      Is called by FPINTDYN.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with routine LAIDDI,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      INTEGER,INTENT(IN) :: KFLD,KADFLD,KAFPB,KST,KEND,KFLDMAX
      INTEGER,INTENT(IN) :: KFPROMA,KFLDBUF,KPKTBUF
      REAL,INTENT(IN) :: PW(KFPROMA,12)
      REAL,INTENT(IN) :: PBUF(KAFPB*KFLDBUF*KPKTBUF)
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:3)
!     OUTPUT:
      REAL,INTENT(OUT) :: PROW(KFPROMA,KFLDMAX)
!     LOCAL:
      REAL ZBUF(KFPROMA,12)
      REAL ZPROD(KFPROMA)
      INTEGER IMAX(1)

!     ------------------------------------------------------------------

!*       1. MEMORY TRANSFER
!           ---------------

      DO JFP=KST,KEND
        ZPROD(JFP)=1.
        ZBUF(JFP, 1)=PBUF(KADFLD+KL0(JFP,1)+1)
        ZBUF(JFP, 2)=PBUF(KADFLD+KL0(JFP,1)+2)
        ZBUF(JFP, 3)=PBUF(KADFLD+KL0(JFP,2)+1)
        ZBUF(JFP, 4)=PBUF(KADFLD+KL0(JFP,2)+2)
        ZBUF(JFP, 5)=PBUF(KADFLD+KL0(JFP,0)+1)
        ZBUF(JFP, 6)=PBUF(KADFLD+KL0(JFP,0)+2)
        ZBUF(JFP, 7)=PBUF(KADFLD+KL0(JFP,1)  )
        ZBUF(JFP, 8)=PBUF(KADFLD+KL0(JFP,1)+3)
        ZBUF(JFP, 9)=PBUF(KADFLD+KL0(JFP,2)  )
        ZBUF(JFP,10)=PBUF(KADFLD+KL0(JFP,2)+3)
        ZBUF(JFP,11)=PBUF(KADFLD+KL0(JFP,3)+1)
        ZBUF(JFP,12)=PBUF(KADFLD+KL0(JFP,3)+2)
      ENDDO

!     ------------------------------------------------------------------

!*       2. SEARCH FOR NEAREST POINT IF ANYONE MISSING 
!           ------------------------------------------

      ZEPS=1.E-12

      DO JW=1,12
        DO JFP=KST,KEND
          ZPROD(JFP)=ZPROD(JFP)*ZBUF(JFP,JW)
        ENDDO
      ENDDO

      DO JFP=KST,KEND
        IF (ZPROD(JFP).LT.ZEPS) THEN
          IMAX=MAXLOC(PW(JFP,1:12))       
          PROW(JFP,KFLD) = ZBUF(JFP,IMAX(1))
        ELSE
          PROW(JFP,KFLD) = MAX(0.,( PW(JFP, 1)*ZBUF(JFP, 1)
     &     + PW(JFP, 2)*ZBUF(JFP, 2)
     &     + PW(JFP, 3)*ZBUF(JFP, 3)
     &     + PW(JFP, 4)*ZBUF(JFP, 4)
     &     + PW(JFP, 5)*ZBUF(JFP, 5)
     &     + PW(JFP, 6)*ZBUF(JFP, 6)
     &     + PW(JFP, 7)*ZBUF(JFP, 7)
     &     + PW(JFP, 8)*ZBUF(JFP, 8)
     &     + PW(JFP, 9)*ZBUF(JFP, 9)
     &     + PW(JFP,10)*ZBUF(JFP,10)
     &     + PW(JFP,11)*ZBUF(JFP,11)
     &     + PW(JFP,12)*ZBUF(JFP,12)))
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPAERO


