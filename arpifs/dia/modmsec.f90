      SUBROUTINE MODMSEC(KGRIBCD,KLEV,CDREPR,CDLTYPE,PSPEC)

!**** *MODMSEC*  - Modify GRIB headers

!     Purpose.  To modify the GRIB headers before calling GRIBEX.
!     --------


!**   Interface.
!     ----------
!        *CALL* *MODMSEC(...)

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
!       Modified : 95-10-03 N. Wedi ( new sections MSEC etc. )
! temporary version valid only for one subdomain 
!       Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of a commented part adding some polar values.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CFCLASS  ,CTYPE    ,LFPART2  ,NCONF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NSPEC
      USE YOMDPHY  , ONLY : NCSS
      USE YOMPHYDS , ONLY : NSOILBGB
      USE YOMDYN   , ONLY : TSTEP
      USE YOESOIL  , ONLY : RDAT     ,RDAW
      USE YOMGRB   , ONLY : MSEC1    ,MSEC4    ,MSTEPLPP ,MSEC2GG  ,
     &            NLOCGRB  ,NTOTENS  ,MSMAXNP  ,MBITSSH  ,NGRBZ    ,
     &            NGRBLNSP ,NGRBMX2T ,NGRBMN2T ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMVAR   , ONLY : NSIM4D, LTWGRA, LTWINC, LTWBGV, LTWCGL
      USE YOMSKF   , ONLY : LTWSKFY, LTWSKFZ

      USE YOMFPD   , ONLY : NLAT
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,NFPLEV

      IMPLICIT LOGICAL(L)



      CHARACTER CDLTYPE*3 ,CDREPR*2
      REAL PSPEC((NFPMAX(1)+1)*(NFPMAX(1)+2))

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------


!*       1.1   TIME INDICATORS
      ISEC  = NSTEP*TSTEP
      IFPSPEC = (NFPMAX(1)+1)*(NFPMAX(1)+2)/2
      IFPSPEC2 = IFPSPEC*2  


      IHOUR = ISEC/3600
      IDAY  = IHOUR/24
      IF (ISEC.LE.0) THEN
        MSEC1(15) = 1
        MSEC1(16) = 0
        MSEC1(17) = 0
        IF(CTYPE.EQ.'an') THEN
          MSEC1(18) = 0
        ELSE
          MSEC1(18) = 1
        ENDIF       
      ELSE
        IF(KGRIBCD.EQ.NGRBMX2T.OR.KGRIBCD.EQ.NGRBMN2T) THEN
          ISTEPLPP = MSTEPLPP(KGRIBCD)
          ISECLPP  = ISTEPLPP*TSTEP
          IHOURLPP = ISECLPP/3600
          IDAYLPP  = IHOURLPP/24
          IF (IHOUR.LE.255) THEN
            MSEC1(15) = 1
            MSEC1(16) = IHOURLPP
            MSEC1(17) = IHOUR
            MSEC1(18) = 2
          ELSEIF (IHOUR.LE.255*3) THEN
            MSEC1(15) = 10
            MSEC1(16) = IHOURLPP/3
            MSEC1(17) = IHOUR/3
            MSEC1(18) = 2
          ELSEIF (IHOUR.LE.255*6) THEN
            MSEC1(15) = 11
            MSEC1(16) = IHOURLPP/6
            MSEC1(17) = IHOUR/6
            MSEC1(18) = 2
          ELSEIF (IHOUR.LE.255*12) THEN
            MSEC1(15) = 12
            MSEC1(16) = IHOURLPP/12
            MSEC1(17) = IHOUR/12
            MSEC1(18) = 2
          ELSE
            MSEC1(15) = 2
            MSEC1(16) = IDAYLPP
            MSEC1(17) = IDAY
            MSEC1(18) = 2
          ENDIF
          MSTEPLPP(KGRIBCD) = NSTEP
        ELSE
          IF (IHOUR.LE.255) THEN
            MSEC1(15) = 1
            MSEC1(16) = IHOUR
            MSEC1(18) = 0
          ELSEIF (IHOUR.LE.65535) THEN
            MSEC1(15) = 1
            MSEC1(16) = IHOUR
            MSEC1(18) = 10
          ELSEIF (IHOUR.LE.65535*3) THEN
            MSEC1(15) = 10
            MSEC1(16) = IHOUR/3
            MSEC1(18) = 10
          ELSEIF (IHOUR.LE.65535*6) THEN
            MSEC1(15) = 11
            MSEC1(16) = IHOUR/6
            MSEC1(18) = 10
          ELSEIF (IHOUR.LE.65535*12) THEN
            MSEC1(15) = 12
            MSEC1(16) = IHOUR/12
            MSEC1(18) = 10
          ELSE
            MSEC1(15) = 2
            MSEC1(16) = IDAY
            MSEC1(18) = 10
          ENDIF   
          MSEC1(17) = 0
        ENDIF
      ENDIF
      MSEC1(19) = 0
      MSEC1(20) = 0

!*        1.2   LEVEL(S)
      IF(CDLTYPE(1:3).EQ.'SFC') THEN      
        ILST = ISRCHEQ(NCSS,NSOILBGB(1,1),1,KGRIBCD)
        ILSQ = ISRCHEQ(NCSS,NSOILBGB(1,2),1,KGRIBCD)
        IF(ILST.LE.NCSS) THEN
          MSEC1(7) = 112
          ZBOT     = SSUM(ILST,RDAT,1)
          ZTOP     = ZBOT-RDAT(ILST)
          MSEC1(8) = MIN( ZTOP*100.0+0.1 , 255.)
          MSEC1(9) = MIN( ZBOT*100.0+0.1 , 255.)
        ELSEIF(ILSQ.LE.NCSS) THEN
          MSEC1(7) = 112
          ZBOT     = SSUM(ILSQ,RDAW,1)
          ZTOP     = ZBOT-RDAW(ILSQ)
          MSEC1(8) = MIN( ZTOP*100.0+0.1 , 255.)
          MSEC1(9) = MIN( ZBOT*100.0+0.1 , 255.)
        ELSE
          MSEC1(7) = 1
          MSEC1(8) = 0
          MSEC1(9) = 0
        ENDIF      
      ELSEIF(CDLTYPE(1:2).EQ.'ML') THEN
        MSEC1(7) = 109
        MSEC1(8) = KLEV
        MSEC1(9) = KLEV
      ELSEIF(CDLTYPE(1:2).EQ.'PL') THEN
        IF(KLEV.GE.100) THEN
          MSEC1(7) = 100
          MSEC1(8) = KLEV/100
          MSEC1(9) = KLEV/100
        ELSE
          MSEC1(7) = 210
          MSEC1(8) = KLEV
          MSEC1(9) = KLEV
        ENDIF
      ELSEIF(CDLTYPE(1:2).EQ.'PV') THEN
        MSEC1(7) = 117
        MSEC1(8) = KLEV
        MSEC1(9) = KLEV
      ELSEIF(CDLTYPE(1:2).EQ.'TH') THEN
        MSEC1(7) = 113        
        MSEC1(8) = KLEV
        MSEC1(9) = KLEV
      ELSE
        WRITE(NULOUT,'('' MODMSEC - LEVEL TYPE NOT SUPPORTED '')')
        CALL ABOR1('MODMSEC: ABOR1 CALLED')
      ENDIF      

!*        1.3   PARAMETER
      MSEC1(6) = KGRIBCD

!*        1.4   PACKING
      IF(CDREPR.EQ.'SH') THEN
        MSEC4(2) = MBITSSH
        MSEC4(4) = 64
        ISTRUNC  = MSMAXNP
        IF(KGRIBCD.EQ.NGRBZ   .AND.CDLTYPE(1:2).EQ.'ML') THEN
          MSEC4(17) = 500
        ELSE IF (KGRIBCD.EQ.NGRBLNSP.AND.CDLTYPE(1:2).EQ.'ML'
     &           .AND..NOT.(     LTWGRA .OR. LTWINC .OR. LTWBGV
     &                      .OR. LTWCGL .OR. LTWSKFY .OR. LTWSKFZ)) THEN
          MSEC4(17) = 500
        ELSEIF(ISTRUNC.LT.NFPMAX(1).AND.LFPART2) THEN
          CALL FITSPEC(PSPEC,ISTRUNC,ZBETA0,ZBETA1)
          ZP        = -ZBETA1
          ZP        = MAX(-9.9,MIN(9.9,ZP))
          MSEC4(17) = INT(ZP*1000.)
        ELSE
          MSEC4(17) = 0   
        ENDIF   
        MSEC4(18) = ISTRUNC
        MSEC4(19) = ISTRUNC
        MSEC4(20) = ISTRUNC
      ELSEIF(CDREPR.EQ.'GG') THEN
        IF(KGRIBCD.EQ.NGRBCC) THEN
          MSEC4(2)  = 8
        ELSEIF(KGRIBCD.EQ.NGRBCLWC.AND.CDLTYPE(1:2).EQ.'PL') THEN
          MSEC4(2)  = 12
        ELSEIF(KGRIBCD.EQ.NGRBCIWC.AND.CDLTYPE(1:2).EQ.'PL') THEN
          MSEC4(2)  = 12
        ELSE   
          MSEC4(2)  = 16
        ENDIF   
        MSEC4(4)  = 0
        MSEC4(17) = 0
        MSEC4(18) = 0
        MSEC4(19) = 0
        MSEC4(20) = 0
      ELSE
        WRITE(NULOUT,'('' MODMSEC - REPR .TYPE NOT SUPPORTED '')')
        CALL ABOR1('MODMSEC: ABOR1 CALLED')
      ENDIF      

!*        1.5   TYPE OF DATA/NUMBER OF DATA POINTS

      IF(CDREPR.EQ.'SH') THEN
        MSEC4(1) =  2*IFPSPEC
        MSEC4(3) = 128
      ELSEIF(CDREPR.EQ.'GG') THEN
        IPTS = 0
        DO JGL=1,NLAT(1)
          IPTS = IPTS+NFPRGRI(JGL)
        ENDDO
         
        MSEC4(1) = IPTS
        MSEC4(3) = 0
      ELSE
        WRITE(NULOUT,'('' MODMSEC - REPR .TYPE NOT SUPPORTED '')')
        CALL ABOR1('MODMSEC: ABOR1 CALLED')
      ENDIF      

!*        1.6    VERTICAL CO-ORDINATE TABLE INCLUDED OR NOT
      IF(CDREPR.EQ.'GG') THEN
        IF(CDLTYPE(1:2).EQ.'ML') THEN
          MSEC2GG(12) = 2*(NFPLEV+1)
        ELSE   
          MSEC2GG(12) = 0
        ENDIF
      ENDIF      

!*        1.7    ECMWF LOCAL GRIB
      IF(NLOCGRB.EQ.1.AND.NTOTENS.EQ.0) THEN
        IF (ISEC.LE.0) THEN
          IF(CTYPE.EQ.'an') THEN
            MSEC1(39) = 2
          ELSEIF(CTYPE.EQ.'oi') THEN
            MSEC1(39) = 4
          ELSEIF(CTYPE.EQ.'3v') THEN
            MSEC1(39) = 5
          ELSEIF(CTYPE.EQ.'4v') THEN
            MSEC1(39) = 6
          ELSEIF(CFCLASS.EQ.'od'.OR.CTYPE.EQ.'fg') THEN
            MSEC1(39) = 3
          ELSE   
            MSEC1(39) = 9
          ENDIF       
        ELSE
          IF(CTYPE.EQ.'4v') THEN
            MSEC1(39) = 6
          ELSE
            MSEC1(39) = 9
          ENDIF
        ENDIF
      ENDIF

!     Set local sectors when SVs computation (CONF 601)
!     - MSEC1(37) = 9    (ECMWF local GRID use definition identifier)
!     - MSEC1(39) = 62   (Type: 62 for SVs)
!     - MSEC1(40) = 1035 (Stream: 1035 for ensemble)

      IF(NLOCGRB.EQ.9.AND.IABS(NCONF)/100.EQ.6) THEN
        MSEC1(37) = 9
        MSEC1(39) = 62
        MSEC1(40) = 1035
      ENDIF

      IF(NLOCGRB.EQ.7.AND.IABS(NCONF)/100.EQ.8) THEN
        MSEC1(42) = NSIM4D
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MODMSEC











