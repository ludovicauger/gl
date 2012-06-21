      SUBROUTINE FPINT12(KFLD,KADFLD,KAFPB,KST,KEND,PROW,PW,PBUF,KL0,
     &                   KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF,LDAMLY,
     &                   KORR,KORR2,PVAL,PTS,PLSM,PMIN,PMAX,
     &                   PSCAL,PTT)

#ifdef DOC

!**** *FPINT12*  - FULL-POS 12-points horizontal interpolator.
!                  Version adapted to FULL-POS of the semi-Lagrangian
!                  interpolation routine LAIDDI, the monotonic version
!                  equivalent to SL interpolation routine LAIDQM can
!                  be activated here with KCOR2=2, KCOR=6.

!                  Calculations are DM-local if distributed memory. 

!     PURPOSE.
!     --------
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!        Performs 12-points interpolations for each point of a row and
!        for one field.
!        If the field is an anomaly, a correcting field is added to
!        recover the absolute value of the field.
!        A final correction is done, depending on the input field itself,
!        (integer KORR).
!        - option 0 means no corrections
!        If KORR2=1:
!           ECMWF:
!        - option 1 is usually for skin reservoir contents,snow depth : 
!                   over sea, reset to zero.
!                   over land, non negative. 
!        - option 2 is usually for soil wetness :
!                   The output field is filtered in order to remain between
!                   a minimum and a maximum value ; then it is reset to
!                   the maximum value over sea
!        - option 3 is usually for Charnock parameter:
                    over land, reset to 0.018.
                    over sea, non negative.
!        - option 4 or 5 or 6 or 7: no correction. 
!        If KORR2=2:
!           ARPEGE:
!        - option 1 is usually for deep soil temperature :
!                   over sea, the output field is reset to an other given
!                   field (surface temperature usualy)
!        - option 2 is usually for snow cover :
!                   The output field is filtered in order to remain above
!                   zero.Then it is reset to zero over sea, and over land
!                   if the surface temperature at this point is below a
!                   threshold.
!        - option 3 is usually for wetness :
!                   The output field is filtered in order to remain between
!                   a minimum and a maximum value ; then it is reset to
!                   the maximum value over sea
!        - option 4 is usually for positive fields :
!                   The output field is filtered in order to remain above
!                   a minimum value
!        - option 5 is usually for land-sea mask
!                   The output field is modified in order to be 0. or 1.
!        - option 6 is usually for normed fields :
!                   The output field is filtered in order to remain between
!                   a minimum value and a maximum value.
!        - option 7 is usually for precipitations :
!                   The output field is filtered in order to remain greater
!                   than a minimum value and to prevent overshoots/undershoots


!**   INTERFACE.
!     ----------
!       *CALL* *FPINT12*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFLD,KADFLD,KFLDMAX,KFLDBUF,KPKTBUF,LDAMLY,KORR,KORR2,
!         PMIN,PMAX,PSCAL and PTT are DM-global.
!        Variables KAFPB,KST,KEND,PROW,PW,PBUF,KL0,KFPROMA,PVAL,PTS and PLSM
!         are DM-local.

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
!         LDAMLY : .TRUE. if the input field is an anomaly.
!         KORR   : kind of correction to perform after interpolations.
!         KORR2  : second control integer for kind of 
!                  correction to perform after interpolations.
!         PVAL   : correcting field if anomaly (climatology).
!         PTS    : auxillary surface temperature.
!         PLSM   : land-sea mask.
!         PMIN   : minimum value of the field in output.
!         PMAX   : maximum value of the field in output.
!         PSCAL  : scaling factor.
!         PTT    : threshold.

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
!      None
!      Is called by FPSURF, FPINTDYN, FPINTPHY.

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
!        R. El Khatib 98-02-13 PMIN and PMAX as arrays
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      INTEGER,INTENT(IN) :: KFLD,KADFLD,KAFPB,KST,KEND
      INTEGER,INTENT(IN) :: KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF
      INTEGER,INTENT(IN) :: KORR,KORR2
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:3)
      REAL,INTENT(IN) :: PMIN(KFPROMA),PMAX(KFPROMA),PTT
      REAL,INTENT(IN) :: PW(KFPROMA,12)
      REAL,INTENT(IN) :: PBUF(KAFPB*KFLDBUF*KPKTBUF), PSCAL(KFPROMA)
      REAL,INTENT(IN) :: PLSM(KFPROMA), PTS(KFPROMA), PVAL(KFPROMA)
      LOGICAL,INTENT(IN) :: LDAMLY
!     OUTPUT:
      REAL,INTENT(OUT) :: PROW(KFPROMA,KFLDMAX)

!     ------------------------------------------------------------------

!*       1. INTERPOLATION
!           -------------

      DO JFP=KST,KEND
        PROW(JFP,KFLD) = ( PW(JFP, 1)*PBUF(KADFLD+KL0(JFP,1)+1)
     &                   + PW(JFP, 2)*PBUF(KADFLD+KL0(JFP,1)+2)
     &                   + PW(JFP, 3)*PBUF(KADFLD+KL0(JFP,2)+1)
     &                   + PW(JFP, 4)*PBUF(KADFLD+KL0(JFP,2)+2)
     &                   + PW(JFP, 5)*PBUF(KADFLD+KL0(JFP,0)+1)
     &                   + PW(JFP, 6)*PBUF(KADFLD+KL0(JFP,0)+2)
     &                   + PW(JFP, 7)*PBUF(KADFLD+KL0(JFP,1)  )
     &                   + PW(JFP, 8)*PBUF(KADFLD+KL0(JFP,1)+3)
     &                   + PW(JFP, 9)*PBUF(KADFLD+KL0(JFP,2)  )
     &                   + PW(JFP,10)*PBUF(KADFLD+KL0(JFP,2)+3)
     &                   + PW(JFP,11)*PBUF(KADFLD+KL0(JFP,3)+1)
     &                   + PW(JFP,12)*PBUF(KADFLD+KL0(JFP,3)+2) )
      ENDDO

!     ------------------------------------------------------------------

!*       2. ANOMALY CORRECTION
!           ------------------

      IF (LDAMLY) THEN
        DO JFP=KST,KEND
          PROW(JFP,KFLD) = PROW(JFP,KFLD) + PVAL(JFP)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       3. SPECIFIC CORRECTIONS
!           --------------------

      IF( KORR2.EQ.1 ) THEN

        IF ( KORR.EQ.1 ) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD)= PLSM(JFP)*MAX(0.,PROW(JFP,KFLD)) 
          ENDDO
        ELSEIF( KORR.EQ.2 ) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD)= PLSM(JFP)*
     &       MIN(PMAX(JFP),MAX(PMIN(JFP),PROW(JFP,KFLD)))
          ENDDO         
        ELSEIF( KORR.EQ.3 ) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = PSCAL(JFP)*PLSM(JFP) +
     &       (1.-PLSM(JFP))*MAX(PMIN(JFP),PROW(JFP,KFLD))
          ENDDO
        ELSEIF( KORR.LT.0 ) THEN
          CALL ABOR1(' FPINT12 : UNKNOWN OPTION KORR')
        ELSEIF( KORR.GT.7 ) THEN
          CALL ABOR1(' FPINT12 : UNKNOWN OPTION KORR')
        ENDIF

      ELSEIF ( KORR2.EQ.2 ) THEN 

        IF (KORR.EQ.1) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = PSCAL(JFP)*
     &           (PLSM(JFP)*PROW(JFP,KFLD) + (1.-PLSM(JFP))*PTS(JFP))
          ENDDO
        ELSEIF (KORR.EQ.2) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = PSCAL(JFP)*
     &                    MAX(0.,PROW(JFP,KFLD))*
     &                    PLSM(JFP)*MAX(0.,SIGN(1.,PTT-PTS(JFP)))
          ENDDO
        ELSEIF (KORR.EQ.3) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = MIN(PMAX(JFP),
     &                       MAX(PMIN(JFP),PROW(JFP,KFLD)))
            PROW(JFP,KFLD) = PSCAL(JFP)*
     &                (PLSM(JFP)*PROW(JFP,KFLD)
     &              + (1.-PLSM(JFP))*PMAX(JFP))
          ENDDO
        ELSEIF (KORR.EQ.4) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = MAX(PMIN(JFP),PROW(JFP,KFLD))
          ENDDO
        ELSEIF (KORR.EQ.5) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = MAX(0.,SIGN(1.,PROW(JFP,KFLD)-0.5))
          ENDDO
        ELSEIF (KORR.EQ.6) THEN
          DO JFP=KST,KEND
            PROW(JFP,KFLD) = MIN(PMAX(JFP),
     &                       MAX(PMIN(JFP),PROW(JFP,KFLD)))
          ENDDO
        ELSEIF (KORR.EQ.7) THEN
!         monotonic interpolation, cf. routine LAIDQM.
          DO JFP=KST,KEND
            ZMAX=MAX(PBUF(KADFLD+KL0(JFP,1)+1),
     &                 PBUF(KADFLD+KL0(JFP,1)+2),
     &                 PBUF(KADFLD+KL0(JFP,2)+1),
     &                 PBUF(KADFLD+KL0(JFP,2)+2))
            ZMIN=MIN(PBUF(KADFLD+KL0(JFP,1)+1),
     &                 PBUF(KADFLD+KL0(JFP,1)+2),
     &                 PBUF(KADFLD+KL0(JFP,2)+1),
     &                 PBUF(KADFLD+KL0(JFP,2)+2))
            PROW(JFP,KFLD) = MIN(ZMAX,MAX(ZMIN,PROW(JFP,KFLD)))
            PROW(JFP,KFLD) = MAX(PMIN(JFP),PROW(JFP,KFLD))
          ENDDO
        ELSEIF( KORR.LT.0 ) THEN
          CALL ABOR1(' FPINT12 : UNKNOWN OPTION KORR')
        ELSEIF( KORR.GT.7 ) THEN
          CALL ABOR1(' FPINT12 : UNKNOWN OPTION KORR')
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPINT12


