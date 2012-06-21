      SUBROUTINE FPHOR12(KFLD,KADFLD,KAFPB,KST,KEND,PROW,PW,PBUF,KL0,
     &                   KFLDMAX,KFPROMA,KFLDBUF,
     &                   KPKTBUF,KBOX,KFPDOM)

#ifdef DOC

!**** *FPHOR12*  - FULL-POS 12-points horizontal interpolator for
!                  "derivatives"

!                  Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        Performs 12-points interpolations for each point of a row and
!        for one field.
!        Loop on subdomains to compute only the points related to one
!        given subdomain.
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16


!**   INTERFACE.
!     ----------
!       *CALL* *FPHOR12*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFLD,KADFLD,KFLDMAX,KFLDBUF,KPKTBUF,KFPDOM are DM-global.
!        Variables KAFPB,KST,KEND,PROW,PW,PBUF,KL0,KFPROMA,KBOX are DM-local.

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
!         KBOX   : subdomain pointer
!         KFPDOM : total number of subdomains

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
      INTEGER,INTENT(IN) :: KFPROMA,KFLDBUF,KPKTBUF,KFPDOM
      REAL,INTENT(IN) :: PW(KFPROMA,12)
      REAL,INTENT(IN) :: PBUF(KAFPB*KFLDBUF*KPKTBUF)
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:3)
      INTEGER,INTENT(IN) :: KBOX(KFPROMA)
!     OUTPUT:
      REAL,INTENT(OUT) :: PROW(KFPROMA,KFLDMAX)

!     ------------------------------------------------------------------

!*       1. INTERPOLATION
!           -------------

      DO JFP=KST,KEND
        PROW(JFP,KFLD) = 0.
      ENDDO

      DO JDOM=1,KFPDOM
        IADFLD=KADFLD+KAFPB*(JDOM-1)
        DO JFP=KST,KEND
          PROW(JFP,KFLD) = PROW(JFP,KFLD) +
     &                     REAL(1-MIN(ABS(JDOM-KBOX(JFP)),1))*
     &                     ( PW(JFP, 1)*PBUF(IADFLD+KL0(JFP,1)+1)
     &                     + PW(JFP, 2)*PBUF(IADFLD+KL0(JFP,1)+2)
     &                     + PW(JFP, 3)*PBUF(IADFLD+KL0(JFP,2)+1)
     &                     + PW(JFP, 4)*PBUF(IADFLD+KL0(JFP,2)+2)
     &                     + PW(JFP, 5)*PBUF(IADFLD+KL0(JFP,0)+1)
     &                     + PW(JFP, 6)*PBUF(IADFLD+KL0(JFP,0)+2)
     &                     + PW(JFP, 7)*PBUF(IADFLD+KL0(JFP,1)  )
     &                     + PW(JFP, 8)*PBUF(IADFLD+KL0(JFP,1)+3)
     &                     + PW(JFP, 9)*PBUF(IADFLD+KL0(JFP,2)  )
     &                     + PW(JFP,10)*PBUF(IADFLD+KL0(JFP,2)+3)
     &                     + PW(JFP,11)*PBUF(IADFLD+KL0(JFP,3)+1)
     &                     + PW(JFP,12)*PBUF(IADFLD+KL0(JFP,3)+2) )
        ENDDO
      ENDDO 

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPHOR12


