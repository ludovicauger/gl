SUBROUTINE EGATHEREIGMD(PFGEGVNS,PFGEDVNS,PFGEGVND,PFGEDVND,&
                       &PFGEGVNQ,PFGEDVNQ,PFGEGVNU,PFGEDVNU)


!**** *EGATHEREIGMD*  - Gather partitioned eigenvectors to global form

!     Purpose.
!     --------
!           Gather global versions of FGExxxx on each PE. Global
!           versions are required to perform Jb calculations.

!**   Interface.
!     ----------
!        *CALL* *EGATHEREIGMD(...)

!        Explicit arguments :
!        --------------------
!        PFGExxxx        : Local Eigenvector arrays  (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Claude Fischer *Meteo-France*

!     Modifications.
!     --------------
!        Original  : 99-06-10
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX
USE YOMCT0   , ONLY : NPRTRW
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : NPRCIDS  ,&
            &MYSENDA  ,MYRECVA  ,NCOMBFLEN
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGEIGMD
USE YOMJG    , ONLY : FGEDVNS  ,FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,&
            &FGEDVND  ,FGEGVND  ,FGEDVNQ  ,FGEGVNQ
USE YEMMPVAR , ONLY : NUEMP    ,MYENS    ,NUEMPP   ,NEALLNS  ,&
            &NEPTRNS


IMPLICIT NONE

REAL_B,INTENT(IN)    :: PFGEGVNS (:,:), PFGEDVNS (:,:,:),&
                      &PFGEGVND (:,:), PFGEDVND (:,:,:),&
                      &PFGEGVNQ (:,:), PFGEDVNQ (:,:,:),&
                      &PFGEGVNU (:,:), PFGEDVNU (:,:,:)

END SUBROUTINE EGATHEREIGMD
