!     ######spl
      MODULE MODI_DGAM
!     ################
!
!
      INTERFACE
!      
!
      SUBROUTINE DGAM(A, X, ACC, G, GSTAR, IFLG, IFLGST)
      
          DOUBLE PRECISION A, X, G, GSTAR
          INTEGER IFLG,IFLGST
!
      END
!
      FUNCTION DLGA(DX)

      DOUBLE PRECISION DX

      END

      END INTERFACE
!
      END MODULE MODI_DGAM
