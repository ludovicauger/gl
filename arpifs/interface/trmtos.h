      SUBROUTINE TRMTOS(PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,PSPVORG,PSPDIVG,
     &                  PSPTG,PSPQG,PSPO3G,PSPSPG,KBUFLEN,KTYPE,LDFULLM)

!**** *trmtos * - Transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.
!              This is done during the spectral space calculations.
!              This routine is the inverse of TRSTOM.


!**   Interface.
!     ----------
!        *call* *trmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPQ     -  distributed humidity
!                             PPO3    -  distributed ozone
!                             PPSP    -  distributed surface pressure
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPO3G  -  ozone columns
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
!        E. Holm    : 97-08-20 Ozone included
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
      USE YOMCT0   , ONLY : NPRTRV
      USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,
     &            MYSETV   ,MYSETN   ,NPTRSVF  ,NPTRLL   ,
     &            MYSENDV  ,MYRECVV  ,MYSENDSETV,MYRECVSETV,
     &            MYSENDN  ,MYRECVN  ,MYSENDSETN,MYRECVSETN,
     &            NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF
      USE YOMTAG   , ONLY : MTAGMS
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN) :: KBUFLEN,KTYPE
      LOGICAL,INTENT(IN) :: LDFULLM

      REAL,INTENT(IN)    :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(IN)    :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(IN)    :: PPO3 (:,:),PPSP (:)
      REAL,INTENT(OUT)   :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(OUT)   :: PSPTG  (:,:),PSPQG  (:,:)
      REAL,INTENT(OUT)   :: PSPO3G (:,:),PSPSPG (:)
      END SUBROUTINE TRMTOS
