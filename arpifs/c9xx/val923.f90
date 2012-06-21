      SUBROUTINE VAL923(LDNEW)


      USE YOMCLI   , ONLY : NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,
     &            STHER    ,SALBN    ,SALBX    ,SALBM    ,SALBG    ,
     &            SALBB    ,SEMIN    ,SEMIX    ,SEMIM    ,SEMIG    ,
     &            SEMIB    ,SDEPN    ,SDEPX    ,SARGN    ,SARGX    ,
     &            SSABN    ,SSABX    ,SRSMN    ,SRSMX    ,SZZ0N    ,
     &            SZZ0M    ,SZZ0B    ,SZZ0U    ,SZZ0D

#ifdef DOC
!**** *GEO923*

!     PURPOSE.
!     --------
!      Compute the constants (YOMCLI) which are used by configuration 923.

!     INTERFACE.
!     ----------
!      CALL VAL923(LDNEW)
!        LDNEW = .FALSE. if old fields required
!        Results in YOMCLI.

!     AUTHORS.
!     --------
!      D. Giard 97-05-06

!     MODIFICATIONS.
!     --------------

#endif
      IMPLICIT LOGICAL(L)
!  Threshold defining the mask
      SMASK= 0.5
!  Value for missing data + 1
      SMANQ=-9998.
!  Land-use types for sea and ice-cap
      NTPMER= 1
      NTPGLA= 2
!  Roughness length : minimum, sea, sea-ice, urban areas, desert
      SZZ0N= 0.001 
      SZZ0M= 0.001 
      SZZ0B= 0.001 
      SZZ0U= 2.500
      SZZ0D= 0.001
!  Ration of thermal to kinetic roughness length
      STHER= 0.10 
!  Albedo : minimum, maximum, sea, ice-cap, sea-ice
      IF (LDNEW) THEN
        SALBN= 0.05
        SALBX= 0.80
      ELSE
        SALBN= 0.07
        SALBX= 0.70
      ENDIF
      SALBM= 0.07 
      SALBG= 0.75
      SALBB= 0.65
!  Emissivity : minimum, maximum, sea, ice-cap, sea-ice
      SEMIN= 0.90
      SEMIX= 1.00
      SEMIM= 0.96
      SEMIG= 0.98
      SEMIB= 0.97
!  Soil depth : minimum, maximum
      SDEPN= 0.10
      SDEPX= 8.00
!  Percentage of clay : minimum, maximum
      SARGN=  3.
      SARGX= 58.
!  Percentage of sand : minimum, maximum
      SSABN=  6.
      SSABX= 92.
!  Minimum surface resistance : minimum, maximum
      SRSMX=5000.
      SRSMN=   1.

      RETURN
      END SUBROUTINE VAL923
