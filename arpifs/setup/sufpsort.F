      SUBROUTINE SUFPSORT(PLAT,KGP,LDCOUNT,KLENROW,LDSORT,KFPSORT,
     &                    KFPROMA,KFPSTAP,KFPTBSR,KFPROF)


      USE YOMCT0   , ONLY : LELAM
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDGUNG   ,NDGUXG
      USE YOMLEG   , ONLY : RLATIG
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YEMGEO   , ONLY : EDELY
      USE YOMCST   , ONLY : RPI

#ifdef DOC

!**** *SUFPSORT*  - FULL-POS SORT

!     PURPOSE.
!     --------
!        To sort the output points so that each resulting group of output 
!        points belongs to a specific model block or task.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSORT*

!        EXPLICIT ARGUMENTS
!        ------------------
!        INPUT : 
!          PLAT    : latitudes of output points
!          KGP     : number of output points
!          LDCOUNT : .TRUE. to count points
!          LDSORT  : .TRUE. to sort points
!          KFPROMA : post-processing horizontal segmentation
!          KFPSTAP : pointers of the first post-processing subrows
!          KFPTBSR : total number of post-processing subrows
!        OUTPUT : 
!          KLENROW : Number of of output points in each model packet
!          KFPSORT : index array of sorted points
!          KFPROF  : Number of points in each post-processing subrows

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above.

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS

!     EXTERNALS.
!     ----------
!        SUROWCT


!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!      Original : 98-10-07 from SUFPSC2/SUFPSC2B
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      LOGICAL, INTENT(IN) :: LDCOUNT, LDSORT
      INTEGER, INTENT(IN) :: KGP
      INTEGER, INTENT(IN) :: KFPROMA, KFPTBSR, KFPSTAP(NDGSAL:NSLBR)
      REAL   , INTENT(IN) :: PLAT(KGP)

      INTEGER, INTENT(OUT) :: KLENROW(NDGSAL:NSLBR)
      INTEGER, INTENT(OUT) :: KFPSORT(KFPROMA,KFPTBSR), KFPROF(KFPTBSR)

!     IFPMYBLK(i): block of the point number i.
!     ZLATIG : array of global model latitudes values, 
!              including the latitudes values of the extra-polar rows
!     IGL1,IGL2 : first and last indexes of latitudes/Y bounds of (local) model packet
!     ZGL1,ZGL2 : first and last values of latitudes/Y bounds of (local) model packet

      INTEGER IGL1(NDGSAL:NSLBR), IGL2(NDGSAL:NSLBR),IFPMYBLK(KGP)  
      REAL    ZGL1(NDGSAL:NSLBR), ZGL2(NDGSAL:NSLBR),ZLATIG(0:NDGLG+1)
      INTEGER ICOUNT(NDGSAL:NSLBR)

!     ------------------------------------------------------------------

!*     1.    COMPUTE FIRST AND LAST LATITUDE/Y BOUNDS OF PACKETS
!            ---------------------------------------------------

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

!*     2.    COUNT AND SORT OUTPUT POINTS
!            ----------------------------

      ICOUNT (:)=0
      IFPMYBLK(:)=-999
      IF (LDSORT) THEN
        KFPSORT(:,:)=-999
        KFPROF (:)  =0
      ENDIF

      DO JSLBR=NDGSAL,NSLBR
        DO JJP=1,KGP
          IF (IFPMYBLK(JJP).EQ.-999) THEN
            INCR=NSLBCT(3,JSLBR)
     &       *NINT(MAX(0.,SIGN(1.,(ZGL1(JSLBR)-PLAT(JJP))
     &       *(PLAT(JJP)-ZGL2(JSLBR)))))
            IF (INCR.EQ.1) THEN
              ICOUNT(JSLBR)=ICOUNT(JSLBR)+1
              IFPMYBLK(JJP)=JSLBR
              IF (LDSORT) THEN
                ISBR=(ICOUNT(JSLBR)-1)/KFPROMA+1
                IRANGE=ICOUNT(JSLBR)-(ISBR-1)*KFPROMA
                IFPCT=KFPSTAP(JSLBR)+ISBR
                KFPSORT(IRANGE,IFPCT)=JJP
                KFPROF(IFPCT)=KFPROF(IFPCT)+1
              ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      IF (LDCOUNT) THEN
        KLENROW(:)=ICOUNT(:)
      ENDIF

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPSORT
