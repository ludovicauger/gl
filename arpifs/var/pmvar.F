      SUBROUTINE PMVAR(PVAR,KLON,KGL,KTEMP,KTIEN)

!      *PMVAR*  - Compute variance (Local Predictability Model).

!     Purpose.
!     --------
!           Compute variance.

!     Interface.
!     ----------
!        *CALL* *PMVAR(PVAR,KLON,KGL,KTEMP)*

!        Explicit arguments :
!        --------------------
!                                PVAR : Variance (output)

!        Implicit arguments :
!        --------------------
!         YOMPM3A
!         YOMPM3B

!     Method.
!     -------
!        Pvar = (RtHt)t * P0 * RtHt

!     Externals.
!     ----------


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV    ,NSPEC2
      USE YOMLUN   , ONLY : NULUSR1
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP
      USE YOMCVA   , ONLY : NVADIM
      USE YOMPM3A  , ONLY : MPARAM
      USE YOMPM3B  , ONLY : RH       ,RPOUR    ,RPOZ     ,RNORM    ,VARI
      USE YOMCST   , ONLY : ROMEGA
      USE YOMGC    , ONLY : RCORI
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMCAIN  , ONLY : CAININ


      REAL ZP0(NVADIM),ZCOUP(NVADIM),ZCOEF(NFLEV)

!       Reading of initial covariances matrix (P0)

      IROF=KLON+NSTAGP(KGL) 
!  Boucle sur les differents parametres !

      DO JJJ=1,5 
        REWIND(NULUSR1)
        READ(NULUSR1) ZP0

!       Initialisation of shape function 

        CALL SUSPE0
        IF (MPARAM.EQ.129) THEN
          ZCORI = MAX(ROMEGA,ABS(RCORI(IROF)))
          DO JLEV=1,NFLEV
            ZCOEF(JLEV) = RPOUR(JLEV,KLON,KGL)
     &       *ZCORI*RPOZ(JLEV,KLON,KGL)/(2.*SQRT(2.))
          ENDDO
        ELSE
          DO JLEV=1,NFLEV
            ZCOEF(JLEV) = 1
          ENDDO
        ENDIF        
        IF (JJJ.EQ.1) THEN
          DO JLEV=1,NFLEV
            DO JSE=1,NSPEC2
              SPVOR(JLEV,JSE) = ZCOEF(JLEV)
            ENDDO
          ENDDO
        ELSEIF (JJJ.EQ.2) THEN  
          DO JLEV=1,NFLEV
            DO JSE=1,NSPEC2
              SPDIV(JLEV,JSE) = ZCOEF(JLEV)
            ENDDO   
          ENDDO
        ELSEIF (JJJ.EQ.3) THEN
          DO JLEV=1,NFLEV
            DO JSE=1,NSPEC2
              SPT(JLEV,JSE)   = ZCOEF(JLEV)
            ENDDO   
          ENDDO  
        ELSEIF (JJJ.EQ.4) THEN
          DO JSE=1,NSPEC2
            SPSP(JSE)       = ZCOEF(NFLEV)
          ENDDO        
        ELSEIF (JJJ.EQ.5) THEN
          DO JSE=1,NSPEC2
!          SPSP(JSE)       = ZCOEF(NFLEV)
          ENDDO 
          DO JLEV=1,NFLEV
            DO JSE=1,NSPEC2
              SPVOR(JLEV,JSE) = ZCOEF(JLEV)
              SPDIV(JLEV,JSE) = ZCOEF(JLEV)
              SPT  (JLEV,JSE) = ZCOEF(JLEV)
            ENDDO
          ENDDO 
        ENDIF
        CALL CAININ (ZCOUP)

!       Computing of P0 X RtHt

        DO JVA=1,NVADIM
          ZP0(JVA)=ZP0(JVA)*RH(JVA)*RNORM(JVA)*RNORM(JVA)
        ENDDO

!       Computing of (RtHt)t X (P0 X RtHt)

        PVAR  = 0.
        ZZVAR = 0.
        DO JVA=1,NVADIM
          ZZZ   = ZP0(JVA)*RH(JVA)*RNORM(JVA)*RNORM(JVA) 
          ZZVAR = ZZVAR + ZZZ
          PVAR  = PVAR  + ZZZ*ZCOUP(JVA)*ZCOUP(JVA)
        ENDDO

!   correction

!     IF (KTEMP.NE.0) THEN
!        PVAR=PVAR*VARI(KTIEN,0)
!     ENDIF  
        IF (MPARAM.EQ.129) THEN
          ZVAR=SQRT(PVAR)/9.81
        ELSE
          ZVAR=SQRT(PVAR)
        ENDIF                   
        IF (JJJ.EQ.1) THEN
          WRITE(0,*) ' '
          WRITE(0,*) 'Contrib VOR : ',ZVAR
        ELSEIF (JJJ.EQ.2) THEN
          WRITE(0,*) 'Contrib DIV : ',ZVAR
        ELSEIF (JJJ.EQ.3) THEN
          WRITE(0,*) 'Contrib T   : ',ZVAR
        ELSEIF (JJJ.EQ.4) THEN
          WRITE(0,*) 'Contrib PS  : ',ZVAR
        ELSEIF (JJJ.EQ.5) THEN
          WRITE(0,*) 'Ect tot     : ',ZVAR
          WRITE(0,*) '  '      
        ENDIF   
      ENDDO

!   Computing of initial factor

      IF (KTEMP.EQ.0) THEN
        ZVAR=VARI(KTIEN,0)*VARI(KTIEN,0) 
        VARI(KTIEN,0)=ZVAR/ZZVAR
        PVAR=PVAR*VARI(KTIEN,0)
        IF (MPARAM.EQ.129) THEN
          ZVAR=SQRT(PVAR)/9.81
        ELSE
          ZVAR=SQRT(PVAR)
        ENDIF       
        WRITE(0,*) 'Ect tot cor : ',ZVAR
        WRITE(0,*) '  '
      ENDIF         

!       End

      RETURN
      END SUBROUTINE PMVAR






