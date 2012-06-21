      SUBROUTINE TRMTOS(PPVOR,PPDIV,PPT,PPQ,PPSP,PSPVORG,PSPDIVG,PSPTG,
     &                  PSPQG,PSPSPG,KBUFLEN,KTYPE,LDFULLM)

!**** *trmtos * - transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.


!**   Interface.
!     ----------
!        *call* *trmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPQ     -  distributed humidity
!                             PPSP    -  distributed surface pressure
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPSPG  -  surface pressure
!                             KBUFLEN -  size of communication buffer
!                             KTYPE   -  1=transpose all fields
!                                        2=transpose T and Ps
!                                        3=do NOT transpose Ps
!                                        4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original   : 95-10-01 
!        L. Isaksen : 96-02-20 NFLSURL,NFLSURG -> NFLSUR,NFLEVG
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block ,change data strucure
!        L. Isaksen : 96-12-12 New KTYPE added
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ
      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NLAGB    ,NPTRSV   ,
     &            NPTRSVF  ,NPTRLL   ,MYSENDB  ,MYRECVB  ,MYSENDSETB,
     &            MYRECVSETB,NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF
      USE YOMTAG   , ONLY : MTAGMS
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(IN)  :: PPT(:,:),PPQ(:,:),PPSP(:)
      REAL,INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
      REAL,INTENT(OUT) :: PSPTG (:,:),PSPQG (:,:)
      REAL,INTENT(OUT) :: PSPSPG (:)
      END SUBROUTINE TRMTOS
