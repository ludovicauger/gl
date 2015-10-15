SUBROUTINE SIGNED_DISTANCE_FIELD( H_FLD, P_DST )
! Distance from current point to the nearest edge point.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  07/2014
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB  
  IMPLICIT NONE
    LOGICAL, INTENT( IN  ) :: H_FLD( :, : )
    REAL,    INTENT( OUT ) :: P_DST( SIZE(H_FLD,1), SIZE(H_FLD,2) )

    REAL  :: Z_INVERSE_DST( SIZE(H_FLD,1), SIZE(H_FLD,2) )

    REAL( KIND = JPRB )  :: ZHOOK_HANDLE

    IF( LHOOK ) CALL DR_HOOK( 'SIGNED_DISTANCE_FIELD', 0, ZHOOK_HANDLE )

    CALL DISTANCE_FIELD(       H_FLD, P_DST         )
    CALL DISTANCE_FIELD( .NOT. H_FLD, Z_INVERSE_DST )

    WHERE( H_FLD ) P_DST = -Z_INVERSE_DST

    IF( LHOOK ) CALL DR_HOOK( 'SIGNED_DISTANCE_FIELD', 1, ZHOOK_HANDLE )
CONTAINS
    SUBROUTINE DISTANCE_FIELD( H_FLD, P_DST )
      IMPLICIT NONE
        LOGICAL, INTENT( IN  ) :: H_FLD( :, : )
        REAL,    INTENT( OUT ) :: P_DST( SIZE(H_FLD,1), SIZE(H_FLD,2) )

        INTEGER :: I_M, I_N, I_INF, I_Q, I_W
        INTEGER :: J_X, J_Y, J_U
        INTEGER :: I_G( SIZE(H_FLD,1), SIZE(H_FLD,2) ), &
                   I_S( SIZE(H_FLD,1) ),                &
                   I_T( SIZE(H_FLD,1) )

        REAL( KIND = JPRB )  :: ZHOOK_HANDLE

        IF( LHOOK ) CALL DR_HOOK( 'SIGNED_DISTANCE_FIELD:DISTANCE_FIELD', 0, ZHOOK_HANDLE )

        I_M = SIZE( H_FLD, 1 )
        I_N = SIZE( H_FLD, 2 )

        I_INF = I_M + I_N

        P_DST = 0.

        !First phase
        DO J_X = 1, I_M
            IF( H_FLD( J_X, 1 ) ) THEN
                I_G( J_X, 1 ) = 1
            ELSE
                I_G( J_X, 1 ) = I_INF
            END IF
            DO J_Y = 2, I_N
                IF( H_FLD( J_X, J_Y ) ) THEN
                    I_G( J_X, J_Y ) = 1
                ELSE
                    I_G( J_X, J_Y ) = 1 + I_G( J_X, J_Y - 1 )
                END IF
            END DO

            DO J_Y = I_N - 1, 1, -1
                IF( I_G( J_X, J_Y + 1 ) < I_G( J_X, J_Y ) ) &
                    I_G( J_X, J_Y ) = 1 + I_G( J_X, J_Y + 1 )
            END DO
        END DO

        !Second phase
#define FUNC( X, I, G ) ((X-I)**2 + G**2)
#define SEP( I, U, G_I, G_U ) (U**2 - I**2 + G_U**2 - G_I**2)/( 2*(U - I) )
        DO J_Y = 1, I_N 
            I_Q    = 1
            I_S(1) = 1
            I_T(1) = 1

            DO J_U = 2, I_M
                DO WHILE( I_Q > 1 .AND.                                     &
                          FUNC( I_T(I_Q), I_S(I_Q), I_G(I_S(I_Q),J_Y) ) >   &
                          FUNC( I_T(I_Q), J_U,      I_G(J_U,     J_Y) ) ) 
                    I_Q = I_Q - 1
                END DO
                IF( I_Q < 1 ) THEN
                    I_Q    = 1
                    I_S(1) = J_U
                ELSE
                    I_W = 1 + SEP( I_S(I_Q), J_U, I_G(I_S(I_Q),J_Y), I_G(J_U,J_Y) )
                    IF( I_W < I_M ) THEN
                        I_Q        = I_Q + 1
                        I_S( I_Q ) = J_U
                        I_T( I_Q ) = I_W
                    END IF
                END IF
            END DO

            DO J_U = I_M, 1, -1
                P_DST( J_U, J_Y ) = SQRT(REAL( FUNC( J_U, I_S(I_Q), I_G(I_S(I_Q),J_Y) ) ))
                IF( J_U == I_T(I_Q) ) I_Q = I_Q - 1
            END DO
        END DO

        PRINT*, MAXVAL(P_DST), MINVAL(P_DST)

        IF( LHOOK ) CALL DR_HOOK( 'SIGNED_DISTANCE_FIELD:DISTANCE_FIELD', 1, ZHOOK_HANDLE )
    END SUBROUTINE DISTANCE_FIELD
END SUBROUTINE SIGNED_DISTANCE_FIELD
