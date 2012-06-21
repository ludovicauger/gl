      SUBROUTINE SUSPECADM(KFILE,LDFIRST,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,
     &  PSPS,PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,PSPUB,PSPVB,LDINOR)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NPPPSH   ,NULASE   ,NULASS   ,NBIAS
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NFLEV    ,NFLEVL   ,NFLEVG   ,NFPASS   ,NPROMA   ,
     &            NFLSUR   ,NMSMAX   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,
     &            NGPBLKS  ,LSPL     ,LSPI     ,NSEFRE
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,NGPTOT   ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMLAP   , ONLY : NVALUE   ,RLAPDI
      USE YOMCST   , ONLY : RDAY
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,N3DINI   ,
     &            NPROC    ,LNHDYN   ,LELAM    ,LBLEND
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,CFNFGI   ,CFNANI   ,NASPIO
      USE YEMOP    , ONLY : CEFNLSH
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,NLOSP    ,TSTEP
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NSTRIN   ,NPTRLL   ,
     &            NBSETLEV ,NBSETSP
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCT3   , ONLY : NSTEP
      USE YOMINI   , ONLY : LBIAS
      USE YEMDYN   , ONLY : TEFRCL
      USE YOMAFN   , ONLY : CNSCVA   ,CNQ      ,CNW      ,CNS

#ifdef DOC

!**** *SUSPECADM*  - Initialize the spectral fields from FA.
!           or Initialize the spectral fields of the ALADIN model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from
!           ARPEGE file or ALADIN files.

!**   Interface.
!     ----------
!        *CALL* *SUSPECADM(.....)*

!        Explicit arguments :
!        --------------------
!        LDFIRST : Logical equal to .TRUE. if initial data
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read
!               KFILE = 5 the CFNPL file is read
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
!        EREESPEDM
!        SPEREESM
!        ESPEREEDM
!        SUOZON

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud *ECMWF*
!        V. Ducrocq  *CNRM/GMAP*   METEO-FRANCE (for aladin version)
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC)
!        D. Giard : 93-08-24 new option KFILE=3
!        R. El Khatib : 95-01-31 new option KFILE=5
!        R. Bubnova:95-01-26 non hydrostatic variables
!        F. Bouttier95-04-25 liquid/solid water fields
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-12-15 J.Boutahar: read the NPPPSH unit file
!                                        in the second part of full-pos
!        Modified 95-12-22 by M.Hamrud    Change of ZREEL layout
!        Modified 96-02-01 A. Horanyi, reorganization of spectral arrays
!                                      for ALADIN
!        Modified 97-04-21 VALPARAISO group : remove of the split filess
!        Modified 97-04-25 VALPARAISO group : adaptation of spectral    
!                          blending for ALADIN from RADNOTI
!        Modified 97-11-04 A. Horanyi ALADIN data assimilation (putting the
!                             modifications of L. Dragulanescu and M. Siroka)
!                             and also some left overs from previous cycles
!        Modified 97-12-12 J.N. Thepaut : do not overwrite the frame of the guess
!                                         with the one from FULLPOS files.
!        Modified 98-01-07 C. Fischer : change ZUVR,ZREEL layout
!        Modified 98-01-12 P.Le Moigne : test of consistency of the date.
!        Modified : 98-02-13 R. El Khatib SPREORD
!        Modified : 98-04-01 R. El Khatib EUVGEOVD
!        Modified : 98-09-08 C. Fischer: read passive tracers in Aladin
!        Modified : 98-09-24 C. Fischer+C. Soci: bypass the conflict file versus
!                            model date for Aladin conf 801
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of LRPOLE in 'CALL CHIEN'.
!          - removal of argument .FALSE. in 'CALL SPEREEDM'.
!     ----------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPSPD(:,:),PSPSVD(:,:)
      REAL PSPW  (:,:),PSPS  (:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
      REAL PSPUB (:),PSPVB(:)

      END SUBROUTINE SUSPECADM
