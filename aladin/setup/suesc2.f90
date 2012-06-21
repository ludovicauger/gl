      SUBROUTINE SUESC2

!**** *SUESC2*   - Initialize control of scan2 (calc in gridpoint space)
!                  for Lateral boundary coupling fields of ALADIN
!                  Called after SUSC2
!     Purpose.
!     --------
!           Initialize YEMIOS and YEMGT3B, the common that controls the
!           multi-tasking and buffer usage in the grid-point
!           calculations under SCAN2MSM for LBC  of ALADIN

!**   Interface.
!     ----------
!        *CALL* *SUESC2*

!        Explicit arguments : None
!        --------------------

!     Method.
!     -------
!       Rewrite the ancien SUESC2 for passing to AL06 

!     Externals.
!     ----------
!     Reference.
!     ----------

!     Author.
!     -------
!        V. Ducrocq  *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-02
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   ,NFLEVG   ,NFGPNH   ,
     &            NDGUXG   ,NDLUNG   ,NDLUXG  
      USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NG3D3    ,NG2D3    ,
     &            LECOBI
      USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LNHDYN   ,LMESSP   ,
     &            NPRINTLEV,LALLOPR
      USE YEMCT0   , ONLY : LEIOLS   ,LQCPL
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YEMIOS   , ONLY : NPCKFGN
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSLBR
      USE YEMGT3B  , ONLY : NBZONLW  ,NBZONLE  ,NELOEN   ,NBZONC   ,
     &            NLENGT3B ,NEDLST   ,GT3BUF
      USE YEMGNHB  , ONLY : NLENGNB  ,GPNHBUF  ,NSTAGNB
      USE YOMINI   , ONLY : NEINI
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,
     &            NPTRFLOFF

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!     1. INITIALISATIONS
!     ------------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR

!     2. NBZONLW, NBZONLE, NELOEN, NBZONC
!     -----------------------------------

      ALLOCATE(NBZONLW(NDGSAL:NDGENL))
      IF (LLP) THEN
        WRITE(NULOUT,9990) 'NBZONLW ',SIZE(NBZONLW ),SHAPE(NBZONLW )
      ENDIF 
      ALLOCATE(NBZONLE(NDGSAL:NDGENL))
      IF (LLP) THEN
        WRITE(NULOUT,9990) 'NBZONLE ',SIZE(NBZONLE ),SHAPE(NBZONLE )
      ENDIF 
      ALLOCATE(NBZONC(NDGSAL:NDGENL))
      IF (LLP) THEN
        WRITE(NULOUT,9990) 'NBZONC ',SIZE(NBZONC ),SHAPE(NBZONC )
      ENDIF 
      ALLOCATE(NELOEN (NDGSAL:NDGENL))
      IF (LLP) THEN
        WRITE(NULOUT,9990) 'NELOEN ',SIZE(NELOEN ),SHAPE(NELOEN )
      ENDIF 

      DO JGL=NDGSAL,NDGENL
        IGLG=MYLATS(JGL)
        IF (IGLG.GT.NBZONG.AND.IGLG.LT.(NDGUXG-NBZONG)+1)THEN
          IF (NSTA(NPTRFLOFF+JGL,MYSETB).GE.NDLUNG.AND.
     &     NSTA(NPTRFLOFF+JGL,MYSETB).LE.NDLUNG+NBZONL) THEN
            IF (NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)
     &       -1.LE.NDLUNG+NBZONL) THEN  
              NBZONLW(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)
              NBZONLE(JGL)=0
              NELOEN(JGL)=0
              NBZONC(JGL)=0
            ELSEIF(NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,
     &       MYSETB)-1     
     &       .LE.NDLUXG-NBZONL) THEN
              NBZONLW(JGL)=NDLUNG+NBZONL-NSTA(NPTRFLOFF+JGL,MYSETB)
              NBZONLE(JGL)=0
              NELOEN(JGL)=0
              NBZONC(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)-NBZONLW(JGL)
            ELSEIF(NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,
     &       MYSETB)-1
     &       .LE.NDLUXG) THEN
              NBZONLW(JGL)=NDLUNG+NBZONL-NSTA(NPTRFLOFF+JGL,MYSETB)
              NBZONLE(JGL)=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+
     &         JGL,MYSETB)-(NDLUXG-NBZONL)
              NELOEN(JGL)=0
              NBZONC(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)- NBZONLW(JGL)-
     &         NBZONLE(JGL)
            ELSE
              NBZONLW(JGL)=NDLUNG+NBZONL-NSTA(NPTRFLOFF+JGL,MYSETB)
              NBZONLE(JGL)=NBZONL
              NELOEN(JGL)=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+
     &         JGL,MYSETB)-NDLUXG-1
              NBZONC(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)- NBZONLW(JGL)-
     &         NBZONLE(JGL)-NELOEN(JGL)
            ENDIF
          ENDIF
          IF (NSTA(NPTRFLOFF+JGL,MYSETB).GT.NDLUNG+NBZONL.AND.
     &     NSTA(NPTRFLOFF+JGL,MYSETB).LE.NDLUXG-NBZONL) THEN
            IF (NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)
     &       -1.LE.NDLUXG-NBZONL) THEN
              NBZONLW(JGL)=0
              NBZONLE(JGL)=0
              NELOEN(JGL)=0
              NBZONC(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)
            ELSEIF (NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,
     &       MYSETB)
     &       -1.LE.NDLUXG) THEN
              NBZONLW(JGL)=0
              NBZONLE(JGL)=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+
     &         JGL,MYSETB)-1-(NDLUXG-NBZONL)
              NELOEN(JGL)=0
              NBZONC(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)-NBZONLE(JGL)
            ELSEIF (NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,
     &       MYSETB)
     &       -1.GT.NDLUXG) THEN
              NBZONLW(JGL)=0
              NBZONLE(JGL)=NBZONL
              NELOEN(JGL)=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+
     &         JGL,MYSETB)-NDLUXG-1
              NBZONC(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)-NBZONLE(JGL)-
     &         NBZONLW(JGL)-NELOEN(JGL)
            ENDIF
          ENDIF
          IF (NSTA(NPTRFLOFF+JGL,MYSETB).GT.NDLUXG-NBZONL.AND.
     &     NSTA(NPTRFLOFF+JGL,MYSETB).LE.NDLUXG) THEN
            IF (NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
     &       .LE.NDLUXG) THEN
              NBZONLW(JGL)=0
              NBZONLE(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)
              NELOEN(JGL)=0
              NBZONC(JGL)=0
            ELSE
              NBZONLW(JGL)=0
              NBZONLE(JGL)=NDLUXG-NSTA(NPTRFLOFF+JGL,MYSETB)+1
              NELOEN(JGL)=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+
     &         JGL,MYSETB)-NDLUXG-1
              NBZONC(JGL)=0
            ENDIF
          ENDIF           
        ELSEIF (IGLG.LE.NBZONG.OR.IGLG.LE.NDGUXG) THEN
          NBZONC(JGL)=0
          IF (NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
     &     .LE.NDLUXG) THEN
            NBZONLW(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)
            NBZONLE(JGL)=0
            NELOEN(JGL)=0
          ELSEIF (NSTA(NPTRFLOFF+JGL,MYSETB).LE.NDLUXG)THEN
            NBZONLW(JGL)=NDLUXG-NSTA(NPTRFLOFF+JGL,MYSETB)+1
            NBZONLE(JGL)=0 
            NELOEN(JGL)=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+
     &       JGL,MYSETB)-NDLUXG-1
          ELSE
            NBZONLW(JGL)=0
            NBZONLE(JGL)=0      
            NELOEN(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)
          ENDIF 
        ELSE
          NBZONLW(JGL)=0
          NBZONLE(JGL)=0
          NELOEN(JGL)=NONL(NPTRFLOFF+JGL,MYSETB)
          NBZONC(JGL)=0
        ENDIF
      ENDDO

!     3. NLENGT3B, GT3BUF
!     -------------------

      IF (LQCPL) THEN
        IFLDS3B=3*(NG3D3*NFLEVG+NG2D3)
      ELSE
        IFLDS3B=2*(NG3D3*NFLEVG+NG2D3)
      ENDIF
      ISUMMEN=0
      DO JGL=NDGSAL,NDGENL
        ISUMMEN=ISUMMEN+NBZONLW(JGL)+
     &                  NBZONLE(JGL)+NELOEN(JGL)     
      ENDDO
      NEDLST=ISUMMEN

      IF (NSTOP.GT.0.OR.NEINI.NE.0.OR.(LECOBI.AND.NCONF.EQ.701)) THEN
        IF (LEIOLS) THEN
          NLENGT3B=1
        ELSE
          NLENGT3B=ISUMMEN*IFLDS3B
        ENDIF
      ELSE
        NLENGT3B=1 
      ENDIF
      ALLOCATE(GT3BUF(NLENGT3B))
      IF (LLP) THEN
        WRITE(NULOUT,9990) 'GT3BUF   ',SIZE(GT3BUF   ),SHAPE(GT3BUF   )
      ENDIF

!     4. NON HYDROSTATIC GRID POINT BUFFER
!        ---------------------------------

      IF (LNHDYN.AND.(NSTOP.GT.0.OR.NEINI.NE.0)) THEN
        DO JGL = NDGSAL,NDGENL
          NSTAGNB(JGL) = -999
        ENDDO
        IF (LMESSP) THEN
          ISUMMEN=NGPTOT
          DO JJPCT = NDGSAL,NSLBR
            NSTAGNB(JJPCT) = 0
          ENDDO
        ELSE 
          ISUMMEN = 0
          DO JJPCT = NDGSAL,NSLBR
            NSTAGNB(JJPCT) = ISUMMEN * NFGPNH
            IGL1 = NSLBCT(1,JJPCT)
            IGL2 = NSLBCT(2,JJPCT)
            IST = NSTABUF(IGL1) + 1
            IEND = NSTABUF(IGL2) + NLOEN(IGL2)
            ILEN = IEND - IST + 1
            ILEN = (ILEN + NPCKFGN - 1)/NPCKFGN
            ISUMMEN = ISUMMEN + ILEN
          ENDDO
        ENDIF
        NLENGNB = ISUMMEN * NFGPNH
      ELSE
        NLENGNB = 1
      ENDIF
      ALLOCATE(GPNHBUF(NLENGNB))
      IF (LLP) THEN
        WRITE(NULOUT,9990) 'GPNHBUF  ',SIZE(GPNHBUF  ),SHAPE(GPNHBUF  )
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUESC2
