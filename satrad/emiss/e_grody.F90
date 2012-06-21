      SUBROUTINE E_GRODY (E_MOD)
      
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

!* Grody (IEEE TGARS, 26, 850-859, 1988), Eq. 5 for snow, 2nd and multi-yr. sea ice, Eq. 6 for others

      USE YOAMSU
      USE YOMLUN2, ONLY : NULOUT

      IMPLICIT NONE

      REAL(KIND=JPRB) E_MOD (NFREQ,NSFC)
      
      INTEGER(KIND=JPIM) ISFC, IFREQ
            
      E_MOD (:,:) = 0.0_JPRB

      DO ISFC = 1, NSFC
         DO IFREQ = 1, NFREQ
	    IF (ISFC == 4 .OR. ISFC == 5 .OR. ISFC == 6 .OR. ISFC == 8 .OR. ISFC == 9) THEN
                E_MOD (IFREQ,ISFC) = (E0 (ISFC) + EI (ISFC) * (F (IFREQ) / W0 (ISFC)) ** K (ISFC)) &
     &                                          / (1.0_JPRB + (F (IFREQ) / W0 (ISFC)) ** K (ISFC))
            ELSE
	        E_MOD (IFREQ,ISFC) = AN (ISFC) + BN (ISFC) * LOG10 (F (IFREQ))
            END IF
	 END DO
      END DO

      RETURN
      END SUBROUTINE E_GRODY
