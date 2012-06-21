      SUBROUTINE COSSMQ(PGLOB,PDOM,PCOL)
!**** *COSSMQ*  - SURFACE OF LOCAL MASQ

!     Purpose.
!     --------
!     EVALUATE THE SURFACE OF THE LOCAL MASQ

!**   Interface.
!     ----------
!        *CALL* *COSSMQ

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        

!     Modifications.
!     --------------

!                  Original : 98-02-15 
!     ------------------------------------------------------------------
      USE YOMCT0    , ONLY : LMESSP,NPRGPEW
      USE YOMDIM    , ONLY : NFLEVL,NDGENL,NDGSAG,NDGENG
      USE YOMDYN    , ONLY : SIDELP
      USE YOMLUN    , ONLY : NULOUT
      USE YOMGEM    , ONLY : NSTAGP,NLOENG
      USE YOMGC     , ONLY : GELAM,GELAT,GM
      USE YOMLEG    , ONLY : RW
      USE YOMCST    , ONLY : RPI
      USE YOMLCZ    , ONLY : NLEVMIN ,NLEVMAX,ALON1,ALON3,
     &                       ALAT1,ALAT3
      USE YOMMP     , ONLY : MYLEVS,MYLATS,MYSETB,NSTA,NONL,
     &                       NPTRFLOFF
!     ------------------------------------------------------------------
      REAL, INTENT(OUT) :: PGLOB,PDOM,PCOL
      REAL :: ZGM,ZGELAM,ZGELAT
      REAL :: ZSGLOBL,ZSDOML,ZDPL
!
!     0. init part
!     ----------------      
      ZGM=0.
      ZGELAT=0.
      ZGELAM=0.
      ZSGLOBL=0.
      ZSDOML=0.
      ZDPL=0.

      WRITE(*,*)ALAT1,ALAT3,ALON1,ALON3
!
!     1. vertical part
!     ----------------
      DO JLEV=1,NFLEVL
         ILEV=MYLEVS(JLEV)
         IF((ILEV.GE.NLEVMIN).AND.(ILEV.LE.NLEVMAX)) THEN
         ZDPL=ZDPL+SIDELP(ILEV)
         ENDIF
      ENDDO
      WRITE(NULOUT,*)"COSSMQ ZDPL",ZDPL
      WRITE(*,*)"COSSMQ ZDPL",ZDPL
      IF(NPRGPEW.GT.1) THEN
        CALL GATHERSUM(ZDPL,PCOL,1)
      ELSE
        PCOL=ZDPL
      ENDIF

!
!     2. horizontal part
!     ------------------
      IF(LMESSP) THEN
         ISTLAT=1
         IENDLAT=NDGENL
      ELSE
         ISTLAT=NDGSAG
         IENDLAT=NDGENG
      ENDIF
      
      DO JGL=ISTLAT,IENDLAT
         IGLG=MYLATS(JGL)
         IF(LMESSP) THEN
            IROF=NSTAGP(JGL)-1
         ELSE
            IROF=NSTAGP(JGL)
         ENDIF
         ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
         IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+
     &           NONL(NPTRFLOFF+JGL,MYSETB)-1
         DO JLON=ISTLON,IENDLON
            IROF=IROF+1
            ZGM=GM(IROF)
            ZGELAT=GELAT(IROF)
            ZGELAM=GELAM(IROF)
            ZSGLOBL=ZSGLOBL+RW(IGLG)/(ZGM**2*NLOENG(IGLG))

            IF(ALON1.LT.ALON3) THEN
              IF (ZGELAT.GE.ALAT3.AND.
     &           ZGELAT.LE.ALAT1.AND.
     &           (ZGELAM.GE.ALON1.AND.
     &           ZGELAM.LE.ALON3)    ) THEN

                ZSDOML=ZSDOML+RW(IGLG)/(ZGM**2*NLOENG(IGLG))

              ENDIF
            ELSE
              IF (ZGELAT.GE.ALAT3.AND.
     &           ZGELAT.LE.ALAT1.AND.
     &           ((ZGELAM.GE.ALON1.AND.
     &           ZGELAM.LE.2.*RPI).OR.
     &           (ZGELAM.GE.0.0  .AND.
     &           ZGELAM.LE.ALON3))  ) THEN

                ZSDOML=ZSDOML+RW(IGLG)/(ZGM**2*NLOENG(IGLG))
              ENDIF
            ENDIF
          ENDDO
        ENDDO
        
      WRITE(NULOUT,*)"COSSMQ ZSGLOBL",ZSGLOBL
      CALL GATHERSUM(ZSGLOBL,PGLOB,1)
      CALL GATHERSUM(ZSDOML,PDOM,1)
      
      RETURN
      END SUBROUTINE COSSMQ
