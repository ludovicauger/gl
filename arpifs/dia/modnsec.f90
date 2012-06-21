      SUBROUTINE MODNSEC(KGRIBCD,KLEV,CDREPR,CDLTYPE,PSPEC)

!**** *MODNSEC*  - Modify GRIB headers

!     Purpose.  To modify the GRIB headers before calling GRIBEX.
!     --------


!**   Interface.
!     ----------
!        *CALL* *MODNSEC(...)

!        Explicit arguments :   KGRIBCD - GRIB code             (input)
!        --------------------   KLEV    - level                 (input)
!                               CDREPR  - representation type   (input)
!                               CDLTYPE - level type            (input)
!                               PSPEC   - data (spectral only)  (input)


!        Implicit arguments :  Common YOMGRB
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   FITSPEC - estimation of P for spectral data
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-18
!       Modified : 95-01-25 M.Hamrud (packing factors for clouds etc.)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CFCLASS  ,CTYPE    ,NCONF    ,LOBSC1   ,
     &            NSTEPINI
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NFLEVG   ,NSMAX    ,NSPEC2G
      USE YOMDPHY  , ONLY : NCSS
      USE YOMPHYDS , ONLY : NSOILBGB
      USE YOMDYN   , ONLY : TSTEP
      USE YOESOIL  , ONLY : RDAT     ,RDAW
      USE YOMGRB   , ONLY : NSEC1    ,NSEC4    ,NSTEPLPP ,NSEC2GG  ,
     &            NLOCGRB  ,NTOTENS  ,NSMAXNP  ,NBITSSH  ,NGRBZ    ,
     &            NGRBLNSP ,NGRBMX2T ,NGRBMN2T ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMGEM   , ONLY : NLOENG
      USE YOMPPC   , ONLY : MPLEV
      USE YOMVAR   , ONLY : NSIM4D, LTWGRA, LTWINC, LTWBGV, LTWCGL 
      USE YOMSKF   , ONLY : LTWSKFY, LTWSKFZ

      IMPLICIT LOGICAL(L)

      CHARACTER CDLTYPE*3 ,CDREPR*2
      REAL PSPEC(NSPEC2G)

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------


!*       1.1   TIME INDICATORS
      ISEC  = NSTEP*TSTEP

      IF(CTYPE.EQ.'fc'.AND.LOBSC1) THEN
        ISEC=ISEC+NSTEPINI*3600
      ENDIF

      IHOUR = ISEC/3600
      IDAY  = IHOUR/24
      IF (ISEC.LE.0) THEN
        NSEC1(15) = 1
        NSEC1(16) = 0
        NSEC1(17) = 0
        IF(CTYPE.EQ.'an'.OR.CTYPE.EQ.'oi') THEN
          NSEC1(18) = 0
        ELSE
          NSEC1(18) = 1
        ENDIF       
      ELSE
        IF(KGRIBCD.EQ.NGRBMX2T.OR.KGRIBCD.EQ.NGRBMN2T) THEN
          ISTEPLPP = NSTEPLPP(KGRIBCD)
          ISECLPP  = ISTEPLPP*TSTEP
          IHOURLPP = ISECLPP/3600
          IDAYLPP  = IHOURLPP/24
          IF (IHOUR.LE.255) THEN
            NSEC1(15) = 1
            NSEC1(16) = IHOURLPP
            NSEC1(17) = IHOUR
            NSEC1(18) = 2
          ELSEIF (IHOUR.LE.255*3) THEN
            NSEC1(15) = 10
            NSEC1(16) = IHOURLPP/3
            NSEC1(17) = IHOUR/3
            NSEC1(18) = 2
          ELSEIF (IHOUR.LE.255*6) THEN
            NSEC1(15) = 11
            NSEC1(16) = IHOURLPP/6
            NSEC1(17) = IHOUR/6
            NSEC1(18) = 2
          ELSEIF (IHOUR.LE.255*12) THEN
            NSEC1(15) = 12
            NSEC1(16) = IHOURLPP/12
            NSEC1(17) = IHOUR/12
            NSEC1(18) = 2
          ELSE
            NSEC1(15) = 2
            NSEC1(16) = IDAYLPP
            NSEC1(17) = IDAY
            NSEC1(18) = 2
          ENDIF
          NSTEPLPP(KGRIBCD) = NSTEP
        ELSE
          IF (IHOUR.LE.255) THEN
            NSEC1(15) = 1
            NSEC1(16) = IHOUR
            NSEC1(18) = 0
          ELSEIF (IHOUR.LE.65535) THEN
            NSEC1(15) = 1
            NSEC1(16) = IHOUR
            NSEC1(18) = 10
          ELSEIF (IHOUR.LE.65535*3) THEN
            NSEC1(15) = 10
            NSEC1(16) = IHOUR/3
            NSEC1(18) = 10
          ELSEIF (IHOUR.LE.65535*6) THEN
            NSEC1(15) = 11
            NSEC1(16) = IHOUR/6
            NSEC1(18) = 10
          ELSEIF (IHOUR.LE.65535*12) THEN
            NSEC1(15) = 12
            NSEC1(16) = IHOUR/12
            NSEC1(18) = 10
          ELSE
            NSEC1(15) = 2
            NSEC1(16) = IDAY
            NSEC1(18) = 10
          ENDIF   
          NSEC1(17) = 0
        ENDIF
      ENDIF
      NSEC1(19) = 0
      NSEC1(20) = 0

!*        1.2   LEVEL(S)
      IF(CDLTYPE(1:3).EQ.'SFC') THEN      
        ILST = ISRCHEQ(NCSS,NSOILBGB(1,1),1,KGRIBCD)
        ILSQ = ISRCHEQ(NCSS,NSOILBGB(1,2),1,KGRIBCD)
        IF(ILST.LE.NCSS) THEN
          NSEC1(7) = 112
          ZBOT     = SSUM(ILST,RDAT,1)
          ZTOP     = ZBOT-RDAT(ILST)
          NSEC1(8) = MIN( ZTOP*100.0+0.1 , 255.)
          NSEC1(9) = MIN( ZBOT*100.0+0.1 , 255.)
        ELSEIF(ILSQ.LE.NCSS) THEN
          NSEC1(7) = 112
          ZBOT     = SSUM(ILSQ,RDAW,1)
          ZTOP     = ZBOT-RDAW(ILSQ)
          NSEC1(8) = MIN( ZTOP*100.0+0.1 , 255.)
          NSEC1(9) = MIN( ZBOT*100.0+0.1 , 255.)
        ELSE
          NSEC1(7) = 1
          NSEC1(8) = 0
          NSEC1(9) = 0
        ENDIF      
      ELSEIF(CDLTYPE(1:2).EQ.'ML') THEN
        NSEC1(7) = 109
        NSEC1(8) = KLEV
        NSEC1(9) = KLEV
      ELSEIF(CDLTYPE(1:2).EQ.'PL') THEN
        IF(MPLEV(KLEV).GE.100) THEN
          NSEC1(7) = 100
          NSEC1(8) = MPLEV(KLEV)/100
          NSEC1(9) = MPLEV(KLEV)/100
        ELSE
          NSEC1(7) = 210
          NSEC1(8) = MPLEV(KLEV)
          NSEC1(9) = MPLEV(KLEV)
        ENDIF
      ELSE
        WRITE(NULOUT,'('' MODNSEC - LEVEL TYPE NOT SUPPORTED '')')
        CALL ABOR1('MODNSEC: ABOR1 CALLED')
      ENDIF      

!*        1.3   PARAMETER
      NSEC1(6) = KGRIBCD

!*        1.4   PACKING
      IF(CDREPR.EQ.'SH') THEN
        NSEC4(2) = NBITSSH
        NSEC4(4) = 64
        ISTRUNC  = NSMAXNP
        IF(KGRIBCD.EQ.NGRBZ    .AND. CDLTYPE(1:2).EQ.'ML') THEN
          NSEC4(17) = 500
        ELSE IF (KGRIBCD.EQ.NGRBLNSP .AND. CDLTYPE(1:2).EQ.'ML'
     &           .AND..NOT.(     LTWGRA .OR. LTWINC .OR. LTWBGV
     &                      .OR. LTWCGL .OR. LTWSKFY .OR. LTWSKFZ)) THEN
          NSEC4(17) = 500
        ELSEIF(ISTRUNC.LT.NSMAX) THEN
          CALL FITSPEC(PSPEC,ISTRUNC,ZBETA0,ZBETA1)
          ZP        = -ZBETA1
          ZP        = MAX(-9.9,MIN(9.9,ZP))
          NSEC4(17) = INT(ZP*1000.)
        ELSE
          NSEC4(17) = 0   
        ENDIF   
        NSEC4(18) = ISTRUNC
        NSEC4(19) = ISTRUNC
        NSEC4(20) = ISTRUNC
      ELSEIF(CDREPR.EQ.'GG') THEN
        IF(KGRIBCD.EQ.NGRBCC) THEN
          NSEC4(2)  = 8
        ELSEIF(KGRIBCD.EQ.NGRBCLWC.AND.CDLTYPE(1:2).EQ.'PL') THEN
          NSEC4(2)  = 12
        ELSEIF(KGRIBCD.EQ.NGRBCIWC.AND.CDLTYPE(1:2).EQ.'PL') THEN
          NSEC4(2)  = 12
        ELSE   
          NSEC4(2)  = 16
        ENDIF   
        NSEC4(4)  = 0
        NSEC4(17) = 0
        NSEC4(18) = 0
        NSEC4(19) = 0
        NSEC4(20) = 0
      ELSE
        WRITE(NULOUT,'('' MODNSEC - REPR .TYPE NOT SUPPORTED '')')
        CALL ABOR1('MODNSEC: ABOR1 CALLED')
      ENDIF      

!*        1.5   TYPE OF DATA/NUMBER OF DATA POINTS
      IF(CDREPR.EQ.'SH') THEN
        NSEC4(1) =  NSPEC2G
        NSEC4(3) = 128
      ELSEIF(CDREPR.EQ.'GG') THEN
        IPTS = 0
        DO JGL=1,NDGL
          IPTS = IPTS+NLOENG(JGL)
        ENDDO
        NSEC4(1) = IPTS
        NSEC4(3) = 0
      ELSE
        WRITE(NULOUT,'('' MODNSEC - REPR .TYPE NOT SUPPORTED '')')
        CALL ABOR1('MODNSEC: ABOR1 CALLED')
      ENDIF      

!*        1.6    VERTICAL CO-ORDINATE TABLE INCLUDED OR NOT
      IF(CDREPR.EQ.'GG') THEN
        IF(CDLTYPE(1:2).EQ.'ML') THEN
          NSEC2GG(12) = 2*(NFLEVG+1)
        ELSE   
          NSEC2GG(12) = 0
        ENDIF
      ENDIF      

!*        1.7    ECMWF LOCAL GRIB
      IF(NLOCGRB.EQ.1.AND.NTOTENS.EQ.0) THEN
        IF (ISEC.LE.0) THEN
          IF(CTYPE.EQ.'an') THEN
            NSEC1(39) = 2
          ELSEIF(CTYPE.EQ.'oi') THEN
            NSEC1(39) = 4
          ELSEIF(CTYPE.EQ.'3v') THEN
            NSEC1(39) = 5
          ELSEIF(CTYPE.EQ.'4v') THEN
            NSEC1(39) = 6
          ELSEIF(CFCLASS.EQ.'od'.OR.CTYPE.EQ.'fg') THEN
            NSEC1(39) = 3
          ELSE   
            NSEC1(39) = 9
          ENDIF       
        ELSE
          IF(CTYPE.EQ.'4v') THEN
            NSEC1(39) = 6
          ELSE
            NSEC1(39) = 9
          ENDIF
        ENDIF
      ENDIF

!     Set local sectors when SVs computation (CONF 601)
!     - NSEC1(37) = 9    (ECMWF local GRID use definition identifier)
!     - NSEC1(39) = 62   (Type: 62 for SVs)
!     - NSEC1(40) = 1035 (Stream: 1035 for ensemble)

      IF(NLOCGRB.EQ.9.AND.IABS(NCONF)/100.EQ.6) THEN
        NSEC1(37) = 9
        NSEC1(39) = 62
        NSEC1(40) = 1035
      ENDIF

      IF(NLOCGRB.EQ.7.AND.IABS(NCONF)/100.EQ.8) THEN
        NSEC1(42) = NSIM4D
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MODNSEC
