      SUBROUTINE SUSPECB(KFILE,PSPVOR,PSPDIV,PSPSP,PSPOR)


      USE YOMMSC   , ONLY : NINTLEN
      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NULCONT  ,NULROTC  ,NBIAS
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NFD2D    ,NFLSUR   ,NSMAX    ,NSPECG   ,
     &            NSPEC2G  ,NSPEC2   ,NS3D     ,NCMAX    ,NCPEC2   ,
     &            NTMAX    ,NTPEC2   ,NUMP     ,NUMCP    ,NUMTP
      USE YOMCST   , ONLY : RDAY     ,RG       ,R
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLAP   , ONLY : NASM0    ,NACM0    ,NATM0    ,NVALUE   ,
     &            NCVALUE  ,MYMS     ,NSPINDX  ,RLAPDI   ,RCAPIN   ,
     &            RTAPDI
      USE YOMCT0   , ONLY : NCONF    ,NQUAD    ,N2DINI   ,NPROC    ,
     &            NPRTRW   ,LARPEGEF ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMRIP   , ONLY : NINDAT
      USE YOMOP    , ONLY : CFNISH   ,CNMCA    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,LINC
      USE YOMGRB   , ONLY : NGRBS3   ,NGRBS2
      USE YOMDYN   , ONLY : TSTEP    ,REFGEO
      USE YOMLFI   , ONLY : LOPDIL   ,LOPROT
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,NPROCM
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G

#ifdef DOC

!**** *SUSPECB*  - Initialize the spectral fields of barotropic model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model (barotropic).

!**   Interface.
!     ----------
!        *CALL* *SUSPECB(....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read
!               PSPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        FAITOU,FADIES,FACILE,FAIRME,LFIMST,LFILAF,GRIBEX,
!        CHIEN,BALADS,TRAGEO

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-11-14
!        Modified : 92-02-14 by R. El Khatib (check file with namelist)
!        Modified : 93-04-13 by L. Labbe (Reads FA files for S.W. + orography)
!        D. Giard : 93-08-24 new option KFILE=3 if N2DINI=2
!        Modified : 93-12-09 by F. Bouttier (cleanup the logic)
!        Modified : 94-03-08 by K. YESSAD (NTMAX instead of NSMAX in TRAGEO).
!        Modified : 94-03-09 by L. Labbe (read ICMRFxxxx+nnnn files, 821)
!        Modified : 94-07-26 by D. Giard (managing matrix files)
!        Modified : 94-09-06 by F. Bouttier (update interface with BALAD)
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-10-12 F.Veerse (add an argument to BALADS interface)
!        Modified : 96-04-04 L.Isaksen (added an argument to BALADS interface,
!                                       and adapted for Message Passing)
!        Modified : 98-01-19 L.Isaksen (bugfix)
!        Modified : 98-01-19 C.Temperton (changed amplitude of R-H wave)
!        98-03-17: R. EL KHATIB : SPREORD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LRPOLE in 'CALL CHIEN'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:)
      REAL PSPDIV(:,:)
      REAL PSPSP (:)
      REAL PSPOR (:)

      END SUBROUTINE SUSPECB
