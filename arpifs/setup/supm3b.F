      SUBROUTINE SUPM3B

!      *SUPM3B*  - Second part setup of 3D Local Predictability Model.

!     Purpose.
!     --------
!           Setup YOMPM3B.

!     Interface.
!     ----------
!        *CALL* *SUPM3B*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     
!     ----------     
!        None     

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30     (SUPM3D)
!        Modification : 95-03-16 (Split of SUPM3D into SUPM3A and SUPM3B)
!                       95-12-25 (CALL SUPCZ : Setup for Stdv of geopotentiel) 
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NSTOP
      USE YOMCVA   , ONLY : NVADIM
      USE YOMPM3A  , ONLY : LWTRJ    ,LP0      ,NPOINT   ,NINC     ,
     &            NECH     ,NCORR    ,MPARAM
      USE YOMPM3B  , ONLY : RESU     ,RH       ,RPOUR    ,RPOZ     ,
     &            RNU      ,RNORM    ,VARI

      IMPLICIT LOGICAL (L)



!     Allocate space

      NECH=NSTOP/NINC + 1
      IF (.NOT.LWTRJ.AND..NOT.LP0) THEN

        ALLOCATE(RH    (NVADIM*NCORR))
        WRITE(NULOUT,9990) 'RH       ',SIZE(RH),SHAPE(RH)
        ALLOCATE(RESU  (NPOINT,NECH,2))
        WRITE(NULOUT,9990) 'RESU     ',SIZE(RESU),SHAPE(RESU)
        ALLOCATE(RNORM (NVADIM))
        WRITE(NULOUT,9990) 'RNORM    ',SIZE(RNORM),SHAPE(RNORM)
        ALLOCATE(VARI  (NPOINT,0:NFLEV))
        WRITE(NULOUT,9990) 'VARI     ',SIZE(VARI),SHAPE(VARI)

        IF (MPARAM.EQ.129) THEN
          ALLOCATE(RPOUR (NFLEV,NDLON,NDGL))
          WRITE(NULOUT,9990) 'RPOUR    ',SIZE(RPOUR),SHAPE(RPOUR)
          ALLOCATE(RPOZ  (NFLEV,NDLON,NDGL))
          WRITE(NULOUT,9990) 'RPOZ     ',SIZE(RPOZ),SHAPE(RPOZ)
          ALLOCATE(RNU   (NFLEV,NDLON,NDGL))
          WRITE(NULOUT,9990) 'RNU      ',SIZE(RNU),SHAPE(RNU)
          CALL SUPCZ       
        ENDIF    

 9990   FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      ENDIF               
      RETURN
      END SUBROUTINE SUPM3B
