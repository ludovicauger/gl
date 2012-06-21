      SUBROUTINE FPOLIS(KFLD,KADFLD,KAFPB,KST,KEND,PROW,PDLO,PDLO2,PBUF,
     &                  KL0,KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF)

#ifdef DOC

!**** *FPOLIS*  - FULL-POS modification value for some points.

!                  Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        Numbering of the points:
!                     13       5       6      14

!                      7     I=1       2       8

!                      9       3       4      10

!                     15      11      12      16
!        Computes a modified value at location I using values of points
!        5,6,7,2,3,4.
!        This routine is written as interpolation routines, but in this 
!        particular case I is assumed to be equal to the point numbered 1
!        in order to use only values of points 5,6,7,2,3,4 to modify the 
!        value. The field to modify is assumed to be positive or zero.
!        Notation zval1, zval2 , etc... for values at the point 1, 2, ...
!        Modification is made as follows:
!         zval1 > 0: no modification (case zindnomod=1).
!         zval1 = 0 (case zindnomod=0): 
!          replace zval1 by zvalx = - Max(zvalnn,zvaln,zvals) where:
!          zvalnn=Max(zval5,zval6) if the longitude of point 1 is strictly
!           between longitudes of 5 and 6 (non-zero linear weight between 5
!           and 6; zwnn=1), zvalnn=zval5 if the longitude of point 1 is equal
!           to the longitude of point 5 (zero linear weight between 5 and 6;
!           zwnn=0).
!          zvaln=Max(zval7,zval2).
!          zvals=Max(zval3,zval4) if the longitude of point 1 is strictly
!           between longitudes of 3 and 4 (non-zero linear weight between 3
!           and 4; zws=1), zvalnn=zval3 if the longitude of point 1 is equal to
!           the longitude of point 3 (zero linear weight between 3 and 4;
!           zws=0).
!        Values:
!         ZVAL8 =PBUF(KADFLD+KL0(JFP,1)+3)
!         ZVAL9 =PBUF(KADFLD+KL0(JFP,2)  )
!         ZVAL10=PBUF(KADFLD+KL0(JFP,2)+3)
!         ZVAL11=PBUF(KADFLD+KL0(JFP,3)+1)
!         ZVAL12=PBUF(KADFLD+KL0(JFP,3)+2)
!         are currently not used in this routine.


!**   INTERFACE.
!     ----------
!       *CALL* *FPOLIS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFLD,KADFLD,KFLDMAX,KFLDBUF,KPKTBUF are DM-global.
!        Variables KAFPB,KST,KEND,PROW,PDLO,PDLO2,PBUF,KL0,KFPROMA are DM-local.

!        INPUT:
!         KFLD   : field index in output row.
!         KADFLD : field index in input buffer.
!         KAFPB  : horizontal dimension of a field in the buffer.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         PDLO   : linear weight for interpolations for latitude of point 5.
!         PDLO2  : linear weight for interpolations for latitude of point 3.
!         PBUF   : buffer which contain the fields to modify.
!         KL0    : index of the four western point (numbered 13, 7, 9, 15)
!                  of the 16 points "interpolation" grid.
!         KFLDMAX: maximum number of fields in row.
!         KFPROMA: length of the output row.
!         KFLDBUF: number of fields in buffer.
!         KPKTBUF: number of packets in buffer
!                  (necessary equal to 1 if distributed memory).

!        OUTPUT:
!         PROW   : modified field.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!      None.
!      Is called by FPMODPREC.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        K. YESSAD (APRIL 1997) after routines FPMODPREC and FPHOR12 of 
!         R. EL KHATIB and some interpolations routines.

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      INTEGER,INTENT(IN) :: KFLD,KADFLD,KAFPB,KST,KEND
      INTEGER,INTENT(IN) :: KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF
      REAL,INTENT(IN) :: PDLO(KFPROMA)
      REAL,INTENT(IN) :: PDLO2(KFPROMA)
      REAL,INTENT(IN) :: PBUF(KAFPB*KFLDBUF*KPKTBUF)
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:2)
!     OUTPUT:
      REAL,INTENT(OUT) :: PROW(KFPROMA,KFLDMAX)

!     ------------------------------------------------------------------

!*       1. VALUE MODIFICATION 
!           ------------------

      DO JFP=KST,KEND

        ZVAL1=PBUF(KADFLD+KL0(JFP,1)+1)
        ZVAL2=PBUF(KADFLD+KL0(JFP,1)+2)
        ZVAL3=PBUF(KADFLD+KL0(JFP,2)+1)
        ZVAL4=PBUF(KADFLD+KL0(JFP,2)+2)
        ZVAL5=PBUF(KADFLD+KL0(JFP,0)+1)
        ZVAL6=PBUF(KADFLD+KL0(JFP,0)+2)
        ZVAL7=PBUF(KADFLD+KL0(JFP,1)  )

        ZWNN=REAL(1-INT(1-PDLO(JFP))) 
        ZVALNN=ZWNN*MAX(ZVAL5,ZVAL6)+(1.-ZWNN)*ZVAL5

        ZVALN=MAX(ZVAL2,ZVAL7)

        ZWS=REAL(1-INT(1-PDLO2(JFP)))
        ZVALS=ZWS*MAX(ZVAL3,ZVAL4)+(1.-ZWS)*ZVAL3

        ZVALX=MAX(ZVALNN,ZVALN)
        ZVALX=MAX(ZVALX,ZVALS)

        ZINDNOMOD=REAL(1-INT(1-MIN(1.,MAX(0.,ZVAL1))))
        PROW(JFP,KFLD) = ZINDNOMOD*ZVAL1 - (1.-ZINDNOMOD)*ZVALX

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPOLIS


