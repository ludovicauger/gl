      SUBROUTINE EINTER0(KPX,KPY,KPINT)


      USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
      USE YOMCT0   , ONLY : LRPLANE
      USE YOMGEM   , ONLY : NSTAGP
      USE YEMGEO   , ONLY : ELAT1    ,ELAT2    ,EDELX    ,EDELY
      USE YOMGC    , ONLY : GM
      USE YOMCST   , ONLY : RPI      ,RA

#ifdef DOC

!     PURPOSE.
!     --------
!       Determination of the size of interpolation boxes.

!**   INTERFACE.
!     ----------
!      CALL EINTER0 (KPX,KPY,KPINT)
!     Input :
!       KPX,KPY : equivalent global resolution of data (longitude,latitude)
!     Output :
!       KPINT :  minimum size of interpolation boxes

!     METHOD.
!     -------
!       KPINT must be odd and at least max( KPX*EDELX/(2*PI) , KPY*EDELY/PI) )

!     EXTERNALS : None.
!     ----------

!     AUTHORS.
!     --------

!         D. Giard  MARCH 97 (from INCLI0)

#endif
      IMPLICIT LOGICAL(L)

      ZEPS=1.E-12
      IF (LRPLANE) THEN
        ZM= 1.E10
        DO JJ=NDGUN,NDGUX
          DO JI=NDLUN,NDLUX
            ZM= MIN(ZM,GM(JI+NSTAGP(JJ)))
          ENDDO
        ENDDO
        ZM= ZM*RA
        ZM= MAX(ZEPS,ZM)
        ZR= COS(MAX(ABS(ELAT1),ABS(ELAT2)))
        ZR= MAX(ZEPS,ZR)
      ELSE
        ZM= 1. 
        ZR= 1. 
      ENDIF
      ZD= MAX(REAL(KPX)/ZR,REAL(2*KPY))
      ZP= ZD*MAX(EDELX,EDELY)/(2.*RPI*ZM)

      IP= MAX(1,INT(ZP))
      IF ((ABS(IP-ZP).LE.ZEPS) .AND. (MOD(IP,2).EQ.1)) THEN
        KPINT= IP
      ELSE
        KPINT= ((IP+1)/2)*2+1
      ENDIF

      RETURN
      END SUBROUTINE EINTER0
