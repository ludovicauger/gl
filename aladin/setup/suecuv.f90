      SUBROUTINE SUECUV(PGM)

!**** *SUECUV * - initialize the curvature terms for the CPG

!     Purpose.
!     --------
!           Initialize COMMON YEMCUV

!**   Interface.
!     ----------
!        *CALL* *SUECUV*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!              COMMON YEMCUV

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-07-03
!        Modified : 95-06-01  F90 
!        Modified : 96-01-25  P. Le Moigne (useless initialization of
!                             RIPI* terms)
!        Modified : 97-06-20  P. Le Moigne cleaning + lmessp
!        Modified : 97-07-10  P. Le Moigne compute gaussian weights
!        Modified : 98-02-26  D. Giard (E923)
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LMESSP   ,LOUTPUT  ,NCONF
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDGENL   ,
     &            NDLSUR   ,NDLSM    ,NSEFRE   ,NDSUR1
      USE YOMLEG   , ONLY : RW       ,RSQM2
      USE YOMGEM   , ONLY : RATATH   ,RATATX   ,NLOENG   ,NSTAGP   ,
     &            NBDYSZG
      USE YEMGEO   , ONLY : LMAP
      USE YOMGC    , ONLY : GM       ,GAW
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,
     &            NPTRFLOFF
      USE YOMMCC   , ONLY : N923     ,LMCC11   ,LN923
      USE YOMCLA   , ONLY : LKEYF

      IMPLICIT LOGICAL (L)


      REAL ZRM(NBDYSZG),ZRMDX(NBDYSZG),ZRMDY(NBDYSZG)
      REAL ZSPM(NSEFRE),ZSPMDX(NSEFRE),ZSPMDY(NSEFRE)
      REAL PGM (0:NDLSUR,NDGSAG:NDGENG)
      REAL ZRATATH (0:NDLSM,NDGSAG:NDGENG)
      REAL ZRATATX (0:NDLSM,NDGSAG:NDGENG)

!     ------------------------------------------------------------------

!*       1.    Compute the derivatives of map factor
!              -------------------------------------


!    Just to prevent from aborting in spectral transforms in 923

      LL923= (LMCC11.OR.(LN923.AND.N923.EQ.1)) .AND. LKEYF

      IF (NCONF.NE.923 .OR. LL923) THEN
        ZRM(:)=0.
        IROF=1
        DO JGL=NDGSAG,NDGENG
          DO JLON=0,NDLSM
            ZRM(IROF)=PGM(JLON,JGL)
            IROF=IROF+1
          ENDDO
        ENDDO

!    This is one case where we need to call ESPEREESM and EREESPESM
!    both with LMESSP = false and true.

        CALL EREESPESM(1,1,ZSPM,ZRM)
        CALL ESPDXDY(1,1,ZSPM,ZSPMDX,ZSPMDY)
        CALL ESPEREESM(1,1,ZSPMDX,ZRMDX)
        CALL ESPEREESM(1,1,ZSPMDY,ZRMDY)
      ENDIF
!     ------------------------------------------------------------------

!*       2.    Initialize RSQM2,RATATH, RATATHX, RW
!              ------------------------------------

      RATATX=0.
      RATATH=0.
      ZRATATX=0.
      ZRATATH=0.


!     REMARK:   RW, RSQM2      COME FROM YOMLEG
!               RATATH, RATATX COME FROM YOMGEM

      DO JGL=1,NDGLG
        RW(JGL)=1./REAL(NDGLG)
      ENDDO

      IF (NCONF.NE.923 .OR. LL923) THEN
        IROF=1
        DO JGL=NDGSAG,NDGENG
          IF (LMAP) THEN
            DO JLON=1,NLOENG(JGL)
              IROF=IROF+1
              ZRATATH(JLON,JGL)= 2.*ZRMDY(IROF)
              ZRATATX(JLON,JGL)=-2.*ZRMDX(IROF)
            ENDDO
            IROF=IROF+NDSUR1
          ELSE
            DO JLON=1,NLOENG(JGL)
              ZRATATH(JLON,JGL)=0.
              ZRATATX(JLON,JGL)=0.
            ENDDO
          ENDIF
        ENDDO
      ENDIF


!     Redefine GM,RATATH, RATATX

      IF (LMESSP) THEN
        ISTLAT=1
        IENDLAT=NDGENL
      ELSE
        ISTLAT=NDGSAG
        IENDLAT=NDGENG
      ENDIF

      IROF=1
      DO JGL=ISTLAT,IENDLAT
        IF (LMESSP) THEN
          IGLG=MYLATS(JGL)
          ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
          IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+
     &     NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSE
          IGLG=JGL
          IROF=NSTAGP(JGL)
          ISTLON=0
          IENDLON=NDLSM
        ENDIF
        DO JLON=ISTLON,IENDLON
          GM(IROF)=PGM(JLON,IGLG)
          RATATH(IROF)=ZRATATH(JLON,IGLG)
          RATATX(IROF)=ZRATATX(JLON,IGLG)
          RSQM2 (IROF)=1.
          GAW(IROF)=RW(IGLG)/REAL(NLOENG(IGLG))
          IROF=IROF+1
        ENDDO
      ENDDO

!* prints of YOMLEG :

      IF (LOUTPUT) THEN
        WRITE(NULOUT,*)' HOMOGENEOUS SETTING OF YOMLEG IN ALADIN '
        WRITE(UNIT=NULOUT,FMT='('' RW ='',F9.3)')RW(1)
        WRITE(UNIT=NULOUT,FMT='('' GAW ='',F9.3)')GAW(1)
        WRITE(UNIT=NULOUT,FMT='('' RSQM2 ='',F9.3)')RSQM2(1)
      ENDIF

      RETURN
      END SUBROUTINE SUECUV
