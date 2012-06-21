      SUBROUTINE ESPNORMSM(KINDPP)

      USE YOMDIM   , ONLY : NFLEV    ,NFTHER   ,NFPASS   ,NFAUX    ,
     &            NFD2D    ,NFLSUR   ,NFPP3M
      USE YEMDIM   , ONLY : NSECPL
      USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPT      ,SPQ      ,SPSV     ,SPSP
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCT0   , ONLY : NSPPR    ,LNHDYN   ,LMESSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPPC   , ONLY : NOPLEV
      USE YOMSPNRM , ONLY : AVNRMSP  ,AVNRMVOR ,AVNRMDIV ,AVNRMT   ,
     &            AVNRMQ   ,AVNRMKE  ,AVNRMSPD ,AVNRMSVD

#ifdef DOC

!****       *ESPNORMSM* - Compute norms in spectral space

!     Purpose.
!     --------
!        Compute the norm in spectral space for all levels and
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ESPNORMSM(KINDPP)

!        Explicit arguments :
!        --------------------

!        KINDPP        0 IF INTEGRATION, 1 IF POST-PROCESSING.    (INPUT)

!        Implicit arguments :  The spectral arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls ESPNORMBL, ESPNORME.
!      Called by CNT4.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-17
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        G. Radnoti: 97-02-15 simplified norms for ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL ZVORNORM(NFLEV),ZDIVNORM(NFLEV)

      REAL ZKENORM(NFLEV)

      REAL ZTHENORM(NFLEV,0:NFTHER)
      REAL ZTHEAVE(0:NFTHER)

      REAL ZPASNORM(NFLEV,0:NFPASS)
      REAL ZPASAVE(0:NFPASS)


      REAL ZAUXNORM(NFLEV,0:NFPP3M)
      REAL ZAUXAVE(0:NFPP3M)

      REAL ZKET1(NSECPL)
      REAL ZKETDER(NSECPL)
      REAL ZKETKE(NSECPL)
      CHARACTER*4 CLVAR
      CHARACTER*8 CLNORMS

!     ------------------------------------------------------------------

!*       1.    Initialisations.
!              ----------------


      WRITE(NULOUT,*) ' ALADIN SPECTRAL NORM COMPUTATION'

      IF(LMESSP) THEN
        CALL ESPNORMDM(KINDPP)
        RETURN                    
      ENDIF 

!  Remark: Below the Laplacian and inverse Laplacian multipliers
!          are set. For reorganized spectral arrays instead of
!          RLEPDIN,RLEPINN one MUST USE RLEPDIM,RLEPINM!!!!!

      DO JM=1,NSECPL
        ZKET1  (JM)=1.
        ZKETDER(JM)=-RLEPDIM(JM)
        ZKETKE( JM)=-RLEPINM(JM)
      ENDDO

      ZTHEAVE(0)=-.9999999
      ZPASAVE(0)=-.9999999
      ZAUXAVE(0) =-.9999999

      IF (KINDPP.EQ.0) THEN
        ILEVX=NFLEV
        ZUSLEVX=1./REAL(NFLEV)
      ELSEIF (KINDPP.EQ.1) THEN
        IF (NOPLEV.EQ.0) THEN
          WRITE (NULOUT,*) 'NOPLEV=0'
          CALL ABOR1('ESPNORMSM: ABOR1 CALLED')
        ELSE
          ILEVX=MIN(NFLEV,NOPLEV)
          ZUSLEVX=1./REAL(ILEVX)
        ENDIF
      ENDIF

      DO JLEV=1,ILEVX
        ZTHENORM(JLEV,0)=-.9999999
        ZPASNORM(JLEV,0)=-.9999999
        ZAUXNORM(JLEV,0) =-.9999999
      ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTE NORMS
!              ------------------


!*       2.1  COMPUTE
      CALL ESPNORMBL(SPVOR,ILEVX,ZVORNORM,ZVORAVE,ZKET1,
     & NFLEV,NFLSUR)
      CALL ESPNORMBL(SPDIV,ILEVX,ZDIVNORM,ZDIVAVE,ZKET1,
     & NFLEV,NFLSUR)
      CALL ESPNORME(SPVOR,SPDIV,SPUB,SPVB,ILEVX,ZKENORM,ZKEAVE,ZKETKE,
     & NFLEV,NFLSUR)

      DO JVAR=1,NFTHER
        CALL ESPNORMBL(SPHV(1,1,JVAR)
     &   ,ILEVX,ZTHENORM(1,JVAR),ZTHEAVE(JVAR),ZKET1,
     &   NFLEV,NFLSUR)
      ENDDO

      DO JVAR=1,NFPASS
        CALL ESPNORMBL(SPSV(1,1,JVAR)
     &   ,ILEVX,ZPASNORM(1,JVAR),ZPASAVE(JVAR),ZKET1,
     &   NFLEV,NFLSUR)
      ENDDO

      IF(NFD2D.GE.0)THEN
        CALL ESPNORMBL(SPSP,1,ZSPNORM,ZSPAVE,ZKET1,1,1)
      ELSE
        ZSPNORM=-.9999999
        ZSPAVE =-.9999999
      ENDIF

      IFAUX1 = MIN((1-KINDPP)*NFAUX+KINDPP*NFPP3M,NFPP3M)
      IF (ALLOCATED(SPAUX)) THEN
        DO JVAR=1,IFAUX1
          CALL ESPNORMBL(SPAUX(1,1,JVAR)
     &     ,ILEVX,ZAUXNORM(1,JVAR),ZAUXAVE(JVAR),ZKET1,
     &     NFLEV,NFLSUR)
        ENDDO
      ENDIF

!*       2.2  STORE AWAY COMPUTED AVERAGE NORMS
      IF(KINDPP.EQ.0)THEN
        I1=MIN(1,NFTHER)
        I2=MIN(2,NFTHER)
        I3=MIN(3,NFTHER)
        I4=MIN(4,NFTHER)
        AVNRMSP =ZSPNORM
        AVNRMVOR=ZVORAVE
        AVNRMDIV=ZDIVAVE
        AVNRMT  =ZTHEAVE(I1)
        AVNRMQ  =ZTHEAVE(I2)
        AVNRMKE =ZKEAVE
        IF(LNHDYN) THEN
          AVNRMSPD=ZTHEAVE(I3)
          AVNRMSVD=ZTHEAVE(I4)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    Print Global Averages.
!              ----------------------


      LLPRTAV=NSPPR.GE.0
      LLPRTLV=NSPPR.GE.1
      LLPRTAL=NSPPR.GE.2

      IF(LLPRTLV) THEN
        WRITE(NULOUT,*)' *** ALADIN NORMS - ', 'KINDPP=',
     &   KINDPP,'***'    
        IF(KINDPP.EQ.0)THEN
          WRITE(NULOUT,'(A)') ' *** (0,0) IN SPECTRAL SPACE ***'
          WRITE(NULOUT,'(1X,A,1X,E21.15)') ' SURFACE PRESSURE ',
     &     SPSP(1)
          IF(NFTHER.GE.2)THEN
            WRITE(NULOUT,'(6(1X,A))') 'LEV'
     &       ,'   TEMPERATURE       '
     &       ,'    HUMIDITY         '
            DO JLEV=1,ILEVX
              WRITE(NULOUT,'(1X,I3,2(1X,E21.15))')JLEV
     &         ,SPT(JLEV,1),SPQ(JLEV,1)
            ENDDO
          ELSEIF(NFTHER.EQ.1)THEN
            WRITE(NULOUT,'(6(1X,A))') 'LEV'
     &       ,'   TEMPERATURE       '
            DO JLEV=1,ILEVX
              WRITE(NULOUT,'(1X,I3,1X,E21.15)')JLEV
     &         ,SPT(JLEV,1)
            ENDDO
          ENDIF
        ENDIF
      ENDIF
      IF(LLPRTAV) THEN
        WRITE(NULOUT,'(A)') '  *** NORMS IN SPECTRAL SPACE ***'
        WRITE(NULOUT,'(A)') ' *** averaged NORM over levels ***'   
        IF (KINDPP.EQ.1) THEN
          WRITE(NULOUT,'(1X,A,1X,E21.15)') '     MSL PRESSURE '
     &     ,ZSPNORM
        ELSEIF (KINDPP.EQ.0) THEN
          WRITE(NULOUT,'(1X,A,1X,E21.15)') ' SURFACE PRESSURE '
     &     ,ZSPNORM
        ENDIF
        IF(NFTHER.GE.2) THEN
          WRITE(NULOUT,'(6(1X,A))') 'LEV'
     &     ,'    VORTICITY        '
     &     ,'    DIVERGENCE       '
     &     ,'   TEMPERATURE       '
     &     ,'    HUMIDITY         '
     &     ,'   KINETIC ENERGY    '
          WRITE(NULOUT,'(1X,A,5(1X,E21.15))')
     &     'AVE',ZVORAVE,ZDIVAVE
     &     ,ZTHEAVE(1),ZTHEAVE(2),ZKEAVE
        ELSE
          WRITE(NULOUT,'(5(1X,A))') 'LEV'
     &     ,'    VORTICITY        '
     &     ,'    DIVERGENCE       '
     &     ,'   TEMPERATURE       '
     &     ,'   KINETIC ENERGY    '
          WRITE(NULOUT,'(1X,A,4(1X,E21.15))')
     &     'AVE',ZVORAVE,ZDIVAVE
     &     ,ZTHEAVE(1),ZKEAVE
        ENDIF
      ENDIF
      IF(LLPRTLV) THEN
        WRITE(NULOUT,*) ' *** NORMS on every level - ',
     &   'KINDPP=',KINDPP,' ***'
        I1=MIN(1,NFTHER)
        I2=MIN(2,NFTHER)
        DO JLEV=1,ILEVX
          WRITE(NULOUT,'(1X,I3,5(1X,E21.15))')JLEV
     &     ,ZVORNORM(JLEV),ZDIVNORM(JLEV)
     &     ,ZTHENORM(JLEV,I1),ZTHENORM(JLEV,I2),ZKENORM(JLEV)
        ENDDO
      ENDIF
      IF (KINDPP.EQ.1) THEN
        IF (ALLOCATED(SPAUX)) THEN
          IF(LLPRTAV) THEN
            WRITE(NULOUT,*) ' *** averaged NORMS over levels - ',
     &          'KINDPP=',KINDPP,'***'
            WRITE(NULOUT,'(4(1X,A))') 'LEV','  GEOPOTENTIAL       '
     &                               ,' RELATIVE HUMIDITY   '
     &                               ,' VERTICAL VELOCITY   '
            I1=MIN(1,NFPP3M)
            I2=MIN(2,NFPP3M)
            I3=MIN(3,NFPP3M)
            WRITE(NULOUT,'(1X,A,3(1X,E21.15))')
     &       'AVE',ZAUXAVE(I1),ZAUXAVE(I2),ZAUXAVE(I3)
          ENDIF
          IF(LLPRTLV) THEN
            WRITE(NULOUT,*) ' *** NORMS on every level: ',
     &          'KINDPP=',KINDPP,' ***'
            DO JLEV=1,ILEVX
              WRITE(NULOUT,'(1X,I3,3(1X,E21.15))')
     &         JLEV,ZAUXNORM(JLEV,I1),ZAUXNORM(JLEV,I2)
     &         ,ZAUXNORM(JLEV,I3)
            ENDDO
          ENDIF
        ENDIF
      ENDIF

      IF (NFPASS.NE.0) THEN
        IF(LLPRTAV) THEN
          WRITE(NULOUT,*) ' *** averaged NORMS over levels - ',
     &     'KINDPP=',KINDPP,' ***'
          WRITE(NULOUT,'(1X,A,5(1X,A,I2,A))') 'LEV'
     &     ,(' SCALAR VAR.   ',JJ,'    ',JJ=1,NFPASS)
          WRITE(NULOUT,'(1X,A,5(1X,E21.15))') 'AVE'
     &     ,(ZPASAVE(JJ),JJ=1,NFPASS)
        ENDIF
        IF(LLPRTLV) THEN
          WRITE(NULOUT,*) ' *** NORMS on every level - ',
     &     'KINDPP=',KINDPP,' ***'
          DO JLEV=1,ILEVX
            WRITE(NULOUT,'(1X,I3,5(1X,E21.15))')JLEV
     &       ,(ZPASNORM(JLEV,JJ),JJ=1,NFPASS)
          ENDDO
        ENDIF
      ENDIF

      IF(LNHDYN) THEN
        I3=MIN(3,NFTHER)
        I4=MIN(4,NFTHER)
        IF(LLPRTAV) THEN
          WRITE(NULOUT,*) ' *** averaged NORMS over levels - ',
     &     'KINDPP=',KINDPP,' ***'
          WRITE(NULOUT,'(3(1X,A))') 'LEV','  PRESS DEPARTURE    '
     &     ,'  VERT  DIVERGENCE   '
          WRITE(NULOUT,'(1X,A,2(1X,E21.15))')
     &     'AVE',ZTHEAVE(I3),ZTHEAVE(I4)
        ENDIF
        IF(LLPRTLV) THEN
          WRITE(NULOUT,*) ' *** NORMS on every level - ',
     &     'KINDPP=',KINDPP,' ***'
          DO JLEV=1,ILEVX
            WRITE(NULOUT,'(1X,I3,2(1X,E21.15))')JLEV
     &         ,ZTHENORM(JLEV,I3),ZTHENORM(JLEV,I4)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       6.    COMPUTE NORMS OF DERIVATIVES IN SPECTRAL SPACE.
!              -----------------------------------------------

      IF(LLPRTAL) THEN

        I1=MIN(1,NFTHER)
        I2=MIN(2,NFTHER)
        DO JVAR=1,NFTHER
          CALL ESPNORMBL(SPHV(1,1,JVAR)
     &     ,ILEVX,ZTHENORM(1,JVAR),ZTHEAVE(JVAR),ZKETDER,NFLEV,NFLSUR)
        ENDDO

        IF(NFD2D.GE.0)THEN
          CALL ESPNORMBL(SPSP,1,ZSPNORM,ZSPAVE,ZKETDER,1,1)
        ELSE
          ZSPNORM=-.9999999
          ZSPAVE =-.9999999
        ENDIF

        WRITE(NULOUT,'(A)')
     &   ' *** NORMS OF DERIVATIVES IN SPECTRAL SPACE ***'
        IF (KINDPP.EQ.0) THEN
          WRITE(NULOUT,'(4(1X,A))') 'LEV','    TEMPERATURE     '
     &     ,'     HUMIDITY       '
     &     ,' SURFACE PRESSURE   '
        ELSEIF (KINDPP.EQ.1) THEN
          WRITE(NULOUT,'(4(1X,A))') 'LEV','    TEMPERATURE     '
     &     ,'     HUMIDITY       '
     &     ,'     MSL PRESSURE   '
        ENDIF
        WRITE(NULOUT,'(1X,A,3(1X,E21.15))') 'AVE',ZTHEAVE(I1)
     &   ,ZTHEAVE(I2),ZSPNORM
        DO JLEV=1,ILEVX
          WRITE(NULOUT,'(1X,I3,2(1X,E21.15))')JLEV,ZTHENORM(JLEV,I1)
     &     ,ZTHENORM(JLEV,I2)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPNORMSM
