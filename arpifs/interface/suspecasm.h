      SUBROUTINE SUSPECASM(KFILE,LDFIRST,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,
     &  PSPS,PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,PSPUB,PSPVB,LDINOR)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NPPPSH   ,NULASE   ,NULASS   ,NBIAS
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NFLEVG   ,NFPASS   ,NFLSUR   ,NMSMAX   ,
     &            NSMAX    ,NSEFRE   ,NSPEC2   ,LSPL     ,LSPI     ,
     &            LSPQ
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,VETAH    ,NSTTYP   ,NHTYP    ,NBDYSZ   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,NSPINDX  ,RLAPDI
      USE YOMCST   , ONLY : RDAY
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,N3DINI   ,
     &            LNHDYN   ,LELAM    ,LMESSP   ,LBLEND
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,CFNFGI   ,CFNANI
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,NLOSP    ,TSTEP
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMINI   , ONLY : LBIAS
      USE YEMLAP   , ONLY : NESM0
      USE YEMOP    , ONLY : CEFNLSH
      USE YEMDYN   , ONLY : TEFRCL
      USE YOMAFN   , ONLY : CNSCVA   ,CNQ      ,CNW      ,CNS

#ifdef DOC

!**** *SUSPECASM*  - Initialize the spectral fields from FA.
!           or Initialize the spectral fields of the ALADIN model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from
!           ARPEGE file or ALADIN files.

!**   Interface.
!     ----------
!        *CALL* *SUSPECASM(.....)*

!        Explicit arguments :
!        --------------------
!        LDFIRST : Logical equal to .TRUE. if initial data
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read
!               KFILE = 5 the CFNPL file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        CCHIEN
!        CHIEN
!        FACILE
!        FADIES
!        FAIRME
!        FAITOU
!        FALSIF
!        LFILAF
!        LFIMST
!        LFINFO
!        REESPESM
!        EREESPESM
!        SPEREESM
!        ESPEREESM
!        SUOZON

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud *ECMWF*
!        V. Ducrocq  *CNRM/GMAP*   METEO-FRANCE (for aladin version)

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC)
!        D. Giard : 93-08-24 new option KFILE=3
!        R. El Khatib : 95-01-31 new option KFILE=5
!        R. Bubnova:95-01-26 non hydrostatic variables
!        F. Bouttier95-04-25 liquid/solid water fields
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        J.N Thepaut : 96-01-31 new option KFILE=6,7
!        Modified : 95-12-15 J.Boutahar: read the NPPPSH unit file
!                                        in the second part of full-pos
!        Modified 95-12-22 by M.Hamrud    Change of ZREEL layout
!        Modified 96-02-01 A. Horanyi, reorganization of spectral arrays
!                                      for ALADIN
!                 96-12-10 G. Radnoti, spectral blendong for ALADIN 
!                 97-11-04 A. Horanyi ALADIN data assimilation (putting the
!                             modifications of L. Dragulanescu and M. Siroka)
!        Modified 97-12-12 J.N. Thepaut : do not overwrite the frame of the guess
!                                         with the one from FULLPOS files.
!        Modified 98-01-12 P.Le Moigne : test of consistency of the date.
!        98-03-17: R. EL KHATIB : SPREORD
!        98-04-01: R. EL KHATIB : EUVGEOVD
!        98-09-08: C. Fischer: read passive tracers for Aladin
!        98-09-24: C. Fischer+C. Soci: bypass the conflict in model versus file
!                                      date for Aladin conf 801
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of LRPOLE in 'CALL CHIEN'.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPSPD(:,:),PSPSVD(:,:)
      REAL PSPW  (:,:),PSPS  (:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
      REAL PSPUB (:),PSPVB(:)
      END SUBROUTINE SUSPECASM
