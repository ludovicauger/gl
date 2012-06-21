      SUBROUTINE SUJBDIAG(CDJBTYPE,KPRT)


      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NSPEC2
      USE YOMCT0   , ONLY : LMESSP
      USE YOMJG    , ONLY : LSUBFG   ,LSAMPL   ,NSAMPVA  ,SAMPLAT  ,
     &            SAMPLON  ,SAMPPRE
      USE YOMCST   , ONLY : RPI
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPO3     ,SPSP     ,SP7SP
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *SUJBDIAG* - Diagnose structure functions implied by background term Jb

!     Purpose. Check the error covariance model.
!     --------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level

!     Implicit arguments : code for change of variable
!     --------------------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-02-07 F.Bouttier : write original
!     97-11-18 E.Holm     : ozone included
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!          - removal of argument .FALSE. in 'CALL SPEUVSM'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!        Arguments
      CHARACTER*10, INTENT(IN) :: CDJBTYPE
      INTEGER, INTENT(IN) :: KPRT
      REAL ZGP(NBDYSZ),ZSP(NSPEC2),ZDLA(NDGL),ZDLON(NDLON) ! work arrays
      REAL ZU(NBDYSZ),ZV(NBDYSZ),ZVOR(NSPEC2),ZDIV(NSPEC2) ! arrays for uv->vd
      REAL ZPVOR,ZPDIV,ZPU,ZPV,ZPT,ZPP,ZPQ,ZPO3,ZPSP       ! autocovariances
      REAL ZPRESF(NFLEV),ZPRESH(0:NFLEV)
      INTEGER IBUF(1),ILAT,ILON,ILEV
      LOGICAL LLSUBFG
!     -----------------------------------------------------------------

!        1. Preliminary checks

      WRITE(NULOUT,*) 'SUJBDIAG - Diagnostic of Jb setups,',
     &     ' config=',CDJBTYPE,' :'
      IF ((CDJBTYPE/='NONSEP93').AND.(CDJBTYPE/='STABAL96').AND.
     &    (CDJBTYPE/='TOTENRGY') )
     &   CALL ABOR1(' SUJBDIAG : Jb configuration not implemented.')
!     -----------------------------------------------------------------

!        2. Diagnose effective background standard errors

!     -----------------------------------------------------------------

!        3. Sample a structure function

      IF(LSAMPL)THEN
        WRITE(NULOUT,*) ' *** Structure function sampling :'
        IF(LMESSP) CALL ABOR1('I am too lazy to code message passing.')

!           3.1. Look for closest gridpoint

!         Search for the closest latitude - SAMPLAT is in degrees
        ZDLA(:)=1000.
        DO JGL=1,NDGL
          ZDLA(JGL)=ABS( SAMPLAT-180./RPI*GELAT(1+NSTAGP(JGL)) )
        ENDDO
        IBUF=MINLOC(ZDLA(:))
        ILAT=IBUF(1)
        WRITE(NULOUT,'('' Closest latitude  is '',F8.2,'' (ilat='',I3,
     &     '') instead of '',F8.2)') 180./RPI*GELAT(1+NSTAGP(ILAT)),
     &     ILAT,SAMPLAT

!         Search for the closest longitude - SAMPLON is in degrees
        IF(SAMPLON.LT.0.) SAMPLON=SAMPLON+360.
        ZDLON(:)=1000.
        DO JLON=1,NLOEN(ILAT)
          ZDLON(JLON)=ABS( SAMPLON-180./RPI*GELAM(JLON+NSTAGP(ILAT)) )
        ENDDO
        IBUF=MINLOC(ZDLON(:))
        ILON=IBUF(1)
        WRITE(NULOUT,'('' Closest longitude is '',F8.2,'' (ilon='',I3,
     &     '') instead of '',F8.2)') 180./RPI*GELAM(ILON),ILON,SAMPLON

!         Search for the closest full model level - SAMPPRE is in Pa
        ZSP(:)=SP7SP(:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPRESH(NFLEV)=ZGP(ILON+NSTAGP(ILAT))
        IF(NLOSP.EQ.0) ZPRESH(NFLEV)=EXP(ZPRESH(NFLEV))
        IF(NSAMPVA.NE.7)THEN
          CALL GPPRE(1,1,1,NFLEV,VAH,VBH,ZPRESH,ZPRESF)
          IBUF=MINLOC(ABS( ZPRESF(:)/100.-SAMPPRE ))
          ILEV=IBUF(1)
          WRITE(NULOUT,'('' Closest pressure is '',F8.1,''hPa (ilev='',
     &       I2,'') instead of '',F8.1)') ZPRESF(ILEV)/100.,ILEV,SAMPPRE
        ELSE
          ILEV=NFLEV
        ENDIF
        WRITE(NULOUT,'(''   (The surface pressure at this point is ''
     &                   ,F8.1,''hPa)'')') ZPRESH(NFLEV)/100.

!          3.2 Build gridpoint test vector

!            3.2.1 Build spectral horizontal structure

        IF(NSAMPVA.GT.2)THEN
!         Build scalar Dirac function at maximum resolution
          ZGP(:)=0.
          ZGP(ILON+NSTAGP(ILAT))=1.
          CALL REESPESM(1,1,ZSP,ZGP)
          CALL SPEREESM(1,1,ZSP,ZGP)
          ZRED=ZGP(ILON+NSTAGP(ILAT))
          WRITE(NULOUT,*) ' Correct a scalar spectral aliasing of ',ZRED
          ZSP(:)=ZSP(:)/ZRED
        ELSE
!         Build wind Dirac function at maximum resolution in vor/div space
          ZU(:)=0.
          ZV(:)=0.
!           fill U- or V-wind and test the result
          IF(NSAMPVA.EQ.1) ZU(ILON+NSTAGP(ILAT))=1.
          IF(NSAMPVA.EQ.2) ZV(ILON+NSTAGP(ILAT))=1.
!         This should be SPEUVAD but it does not seem to work (why ?)
          CALL UVSPESM(ZVOR,ZDIV,ZU,ZV,1,1,1)
          CALL SPEUVSM(ZVOR,ZDIV,ZU,ZV,1,1,1)
          IF(NSAMPVA.EQ.1) ZRED=ZU(ILON+NSTAGP(ILAT))
          IF(NSAMPVA.EQ.2) ZRED=ZV(ILON+NSTAGP(ILAT))
          WRITE(NULOUT,*) ' Correct a wind spectral aliasing of ',ZRED
          ZVOR(:)=ZVOR(:)/ZRED
          ZDIV(:)=ZDIV(:)/ZRED
        ENDIF

!          3.2.2   Fill model arrays in vor/div/T,ps/q space
!                  Scaling will be corrected later

        CALL SUSPE0
        IF(NSAMPVA.LE.2)THEN
!         U or V-wind has already been prepared
          SPVOR(ILEV,:)=ZVOR(:)*100.
          SPDIV(ILEV,:)=ZDIV(:)*100.
        ELSEIF(NSAMPVA.EQ.3)THEN
!         geopotential height z, needs to be converted into T,ps space
          SPT(ILEV,:)=ZSP(:)
          CALL CVARU2I
        ELSEIF(NSAMPVA.EQ.4)THEN
!         temperature T
          SPT(ILEV,:)=ZSP(:)
        ELSEIF(NSAMPVA.EQ.5)THEN
!         specific humidity q
          SPQ(ILEV,:)=ZSP(:)
        ELSEIF(NSAMPVA.EQ.6)THEN
!         ozone O3
          SPO3(ILEV,:)=ZSP(:)
        ELSEIF(NSAMPVA.EQ.7)THEN
!         surface pressure
          SPSP(:)=ZSP(:)
          IF(NLOSP.EQ.0) SPSP(:)=SPSP(:)/ZPRESH(NFLEV)
        ELSE
          CALL ABOR1(' Unexpected NSAMPVA value')
        ENDIF

!         3.3  Multiply by error covariance matrix implied by Jb
!           if Jb(X)=Xt Pt P X and P=CHAVAR
!           then covmat= P-1 P-t = CHAVARIN CHAVARINAD (times scalar product)

!         Get input values at test point
        ZSP(:)=SPVOR(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZSP(:)=SPDIV(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZSP(:)=SPT(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZSP(:)=SPQ(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZSP(:)=SPO3(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZSP(:)=SPSP(:)
        CALL SPEREESM(1,1,ZSP,ZGP)
!       inverse adjoint of the preconditioner (without trajectory)
        LLSUBFG=LSUBFG
        CALL CHAVARINAD
        CALL CHAVARIN
!         Compute output field values at test point
!         Vorticity
        ZSP(:)=SPVOR(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPVOR=ZGP(ILON+NSTAGP(ILAT))
!         Divergence
        ZSP(:)=SPDIV(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPDIV=ZGP(ILON+NSTAGP(ILAT))
!         U and V wind
        ZVOR(:)=SPVOR(ILEV,:)
        ZDIV(:)=SPDIV(ILEV,:)
        CALL SPEUVSM(ZVOR,ZDIV,ZU,ZV,1,1,1)
        ZPU=ZU(ILON+NSTAGP(ILAT))
        ZPV=ZV(ILON+NSTAGP(ILAT))
!         Temperature
        ZSP(:)=SPT(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPT=ZGP(ILON+NSTAGP(ILAT))
!         q Humidity
        ZSP(:)=SPQ(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPQ=ZGP(ILON+NSTAGP(ILAT))
!         O3 Ozone
        ZSP(:)=SPO3(ILEV,:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPO3=ZGP(ILON+NSTAGP(ILAT))
!         Surface pressure
        ZSP(:)=SPSP(:)
        CALL SPEREESM(1,1,ZSP,ZGP)
        ZPSP=ZGP(ILON+NSTAGP(ILAT))
        IF(NLOSP.EQ.0) ZPSP=ZPSP*ZPRESH(NFLEV)

        WRITE(NULOUT,*) ' Output field values at test point :'
        WRITE(NULOUT,*) ' vor=',ZPVOR,'   div=',ZPDIV
        WRITE(NULOUT,*) '   U=',ZPU,  '     V=',ZPV
        WRITE(NULOUT,*) '   T=',ZPT,  '     q=',ZPQ
        WRITE(NULOUT,*) '  O3=',ZPO3, '    Ps=',ZPSP 

!         Hacking call to postprocessing
!cc        LTWINC=.TRUE.
!cc        Hack to write spvor,spdiv with U,V codes
!cc        NGRBVO=131
!cc        NGRBD=132
!cc      print*,'#DBG# calling hacked wrplppg'
!cc        CALL WRPLPPG('A')
!cc        NGRBVO=138
!cc        NGRBD=155
!cc        LTWINC=.FALSE.
!cc
!cc          ZMET=1.+FLOAT(MIN(1,JM))
!cc          DO JIR=0,MIN(1,JM)
!cc           DO JN=JM,NSMAX
!cc              INM = NASM0(JM)+(JN-JM)*2+JIR
!cc              SPVOR(1:NFLEV,INM)=-RLAPIN(JN)*2.*SPVOR(1:NFLEV,INM)
!cc              SPDIV(1:NFLEV,INM)=-RLAPIN(JN)*2.*SPDIV(1:NFLEV,INM)
!cc              SPT(1:NFLEV,INM)=2.*SPT(1:NFLEV,INM)
!cc              SPQ(1:NFLEV,INM)=2.*SPQ(1:NFLEV,INM)
!cc            ENDDO
!cc          ENDDO
!cc        ENDDO

        WRITE(NULOUT,*) ' SUJBDIAG COMPLETED, END OF THE IFS JOB.'
        STOP
      ENDIF

      RETURN
      END SUBROUTINE SUJBDIAG
