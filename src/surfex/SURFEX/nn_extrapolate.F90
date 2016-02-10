MODULE NN_EXTRAPOLATE
! In this module implemented fast inplace nearest neighbour interpolation/extrapolation.
! For fast nearest neighbour search used kD-tree.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  08/2014
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB 
  IMPLICIT NONE
  PRIVATE

    PUBLIC :: NEAREST_NEIGHBOUR_EXTRAPOLATE
    ! This type must have 16-byte size.
    TYPE :: INDEXED
        SEQUENCE
        REAL   (KIND=KIND(0.0D0)) :: VALUE
        INTEGER(KIND=KIND(0.0D0)) :: IDX
    END TYPE

    TYPE :: T_SINCOS
        REAL :: SIN
        REAL :: COS
        REAL :: VAL
    END TYPE T_SINCOS

    TYPE :: KD_NODE
        LOGICAL                :: G_IS_X_SECTION
        REAL                   :: Z_X_VAL,          &
                                  Z_Y_VAL,          &
                                  Z_F_VAL
        TYPE(T_SINCOS) :: LON, LAT

        TYPE(KD_NODE), POINTER :: LEFT   => NULL(), &
                                  RIGHT  => NULL(), &
                                  PARENT => NULL()
    END TYPE

  CONTAINS
    FUNCTION SINCOS(P_X) RESULT(RES)
      IMPLICIT NONE
        REAL, INTENT(IN) :: P_X
        TYPE(T_SINCOS) :: RES

        INTEGER, PARAMETER :: DBL = SELECTED_REAL_KIND(15,307)
        REAL, PARAMETER :: XPI = 2.0_DBL*ASIN(1.0_DBL)

        RES%SIN = SIN(P_X*XPI/180._DBL)
        RES%COS = COS(P_X*XPI/180._DBL)
        RES%VAL = P_X
    END FUNCTION SINCOS


    SUBROUTINE NEAREST_NEIGHBOUR_EXTRAPOLATE( P_FLD, P_LONS, P_LATS, O_MASK, O_EXT_MASK )
      IMPLICIT NONE
        REAL,    INTENT( IN OUT )                         :: &
            P_FLD(:) !< Field which should be filled
        REAL,    INTENT( IN     ), DIMENSION(SIZE(P_FLD)) :: &
            P_LONS,     & !< Longitudes vector
            P_LATS        !< Latitudes vector
        LOGICAL, INTENT( IN     ) :: O_MASK(SIZE(P_FLD)) !< Mask, .TRUE. values indicate data, .FALSE. -- cells, which should be extrapolated
        LOGICAL, INTENT( IN     ), OPTIONAL :: O_EXT_MASK(SIZE(P_FLD)) !< Explicit extrapolation mask, if we want to fill only some of undefined cells

        LOGICAL :: G_EXT_MASK(SIZE(P_FLD))

        TYPE(KD_NODE), POINTER :: TZ_ROOT, TZ_LEAF
        INTEGER, ALLOCATABLE   :: I_MASK(:), I_EXT_MASK(:)

        INTEGER :: JI, JI_MASK, JI_EXT_MASK
        REAL    :: Z_LAT, Z_LON

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'NEAREST_NEIGHBOUR_EXTRAPOLATE', 0, ZHOOK_HANDLE )

        NULLIFY(TZ_ROOT, TZ_LEAF)

        G_EXT_MASK = .NOT. O_MASK
        IF(PRESENT(O_EXT_MASK)) G_EXT_MASK = O_EXT_MASK
        ALLOCATE( I_MASK(COUNT(O_MASK)), I_EXT_MASK(COUNT(G_EXT_MASK)) )

        ! Construct index vectors for data and extrapolation points.
        JI_MASK     = 1
        JI_EXT_MASK = 1
        DO JI = 1, SIZE(P_FLD)
            IF(O_MASK(JI)) THEN
                I_MASK(JI_MASK) = JI
                JI_MASK = JI_MASK + 1
            END IF
            IF(G_EXT_MASK(JI)) THEN
                I_EXT_MASK(JI_EXT_MASK) = JI
                JI_EXT_MASK = JI_EXT_MASK + 1
            END IF
        END DO

        IF(JI_EXT_MASK-1 == SIZE(P_FLD)) THEN
            WRITE(*,*) 'Nothing to extrapolate...'
            DEALLOCATE(I_MASK,I_EXT_MASK)
            IF( LHOOK ) CALL DR_HOOK( 'NEAREST_NEIGHBOUR_EXTRAPOLATE', 1, ZHOOK_HANDLE )
            RETURN
        ELSE
            WRITE(*,*) 'Extrapolation of ', JI_EXT_MASK-1, ' points...'
        END IF

        CALL BUILD_KD_TREE( P_LONS(I_MASK), P_LATS(I_MASK), P_FLD(I_MASK), .TRUE., NULL(TZ_ROOT), TZ_ROOT )

        DO JI = 1, JI_EXT_MASK - 1
            Z_LAT = P_LATS(I_EXT_MASK(JI))
            Z_LON = P_LONS(I_EXT_MASK(JI))
            CALL NEAREST_NEIGHBOUR( TZ_ROOT, SINCOS(Z_LON), SINCOS(Z_LAT), TZ_LEAF )
            P_FLD(I_EXT_MASK(JI)) = TZ_LEAF%Z_F_VAL
        END DO
        DEALLOCATE(I_MASK,I_EXT_MASK)
        CALL RELEASE_KD_TREE(TZ_ROOT)

        IF( LHOOK ) CALL DR_HOOK( 'NEAREST_NEIGHBOUR_EXTRAPOLATE', 1, ZHOOK_HANDLE )
    END SUBROUTINE NEAREST_NEIGHBOUR_EXTRAPOLATE

    RECURSIVE SUBROUTINE NEAREST_NEIGHBOUR( TP_TREE, P_LON, P_LAT, TP_NN_LEAF )
      IMPLICIT NONE
        TYPE(KD_NODE), POINTER, INTENT(IN) :: TP_TREE
        TYPE(T_SINCOS),         INTENT(IN) :: P_LON, P_LAT
        TYPE(KD_NODE), POINTER             :: TP_NN_LEAF

        TYPE(KD_NODE), POINTER :: TZ_N_LEAF, TZ_CURRENT, TZ_PARENT
        REAL    :: Z_DIST, Z_CURR_BEST
        LOGICAL :: G_CROSS

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'NEAREST_NEIGHBOUR', 0, ZHOOK_HANDLE )

        IF(.NOT. ASSOCIATED(TP_TREE)) THEN
            TP_NN_LEAF => NULL()
        ELSE
            ! For first guess we use leaf, which contains givent point
            CALL FIND_NEAR_LEAF( TP_TREE, P_LON%VAL, P_LAT%VAL, TZ_N_LEAF )

            Z_CURR_BEST = DISTANCE( P_LON, P_LAT, TZ_N_LEAF%LON, TZ_N_LEAF%LAT )

            TZ_CURRENT => TZ_N_LEAF !%PARENT
            TP_NN_LEAF => TZ_N_LEAF

            ! First estimate may be not the nearest point. Ex:
            !
            !              |
            !              o
            !    0       x |        o
            !              |-----o--------
            !              |
            !              |
            ! -----o--------
            !              |     o
            !              |
            !         o    |
            !              |
            !
            ! where 'o' is the data point in tree,
            !       'x' is the given point,
            !       '0' is the first estimate, data point stored int the nearer leaf,
            !       lines -- splitting axes.
            ! We should refine our first estimate. To do that we should traverse the
            ! tree backwards from leaf to root and check, do we have intersection
            ! between the splitting axis and circle with center in given point and
            ! radius equals to the distance between given point and current nearest
            ! neighbout best estimate. If we do, nearest point may be in another leaf.
            DO WHILE( ASSOCIATED(TZ_CURRENT) )
                Z_DIST = DISTANCE( P_LON, P_LAT, TZ_CURRENT%LON, TZ_CURRENT%LAT )
                IF( Z_DIST < Z_CURR_BEST ) THEN
                    Z_CURR_BEST = Z_DIST
                    TP_NN_LEAF => TZ_CURRENT
                END IF

                ! Check intersection betweent best estimate circle and splitting axis.
                IF( TZ_CURRENT%G_IS_X_SECTION ) THEN
                    G_CROSS = DISTANCE( P_LON, P_LAT, TZ_CURRENT%LON, P_LAT) < Z_CURR_BEST
                ELSE
                    G_CROSS = DISTANCE( P_LON, P_LAT, P_LON, TZ_CURRENT%LAT) < Z_CURR_BEST
                END IF

                IF(G_CROSS) THEN
                    IF( ASSOCIATED(TZ_CURRENT%LEFT, TARGET=TZ_N_LEAF) ) THEN !Previous node was the left branch of the current node
                        TZ_N_LEAF => NULL()
                        IF(ASSOCIATED(TZ_CURRENT%RIGHT)) THEN
                            ! We have sub-tree as the right branch of the current node.
                            ! Now we should invoke nearest_neighbour routine to
                            ! find the nearest point in this subtree. To do this
                            ! we should convert the sub-tree to the full tree.
                            ! This can be done by removing the pointer to the parent
                            ! node, since the root of the full tree should have
                            ! no parents. So, we will store pointer to parent in
                            ! temporary variable and nullify that pointer in the
                            ! right branch of the current node.
                            TZ_PARENT => TZ_CURRENT%RIGHT%PARENT
                            NULLIFY(TZ_CURRENT%RIGHT%PARENT)

                            CALL NEAREST_NEIGHBOUR( TZ_CURRENT%RIGHT, P_LON, P_LAT, TZ_N_LEAF )

                            ! Now we can restore pointer to the parent of the
                            ! right branch.
                            TZ_CURRENT%RIGHT%PARENT => TZ_PARENT
                        END IF
                    ELSE ! Previous node was the right branch
                        TZ_N_LEAF => NULL()
                        IF(ASSOCIATED(TZ_CURRENT%LEFT )) THEN
                            TZ_PARENT => TZ_CURRENT%LEFT%PARENT
                            NULLIFY(TZ_CURRENT%LEFT%PARENT)

                            CALL NEAREST_NEIGHBOUR( TZ_CURRENT%LEFT,  P_LON, P_LAT, TZ_N_LEAF )

                            TZ_CURRENT%LEFT%PARENT => TZ_PARENT
                        END IF
                    END IF

                    IF(ASSOCIATED(TZ_N_LEAF)) THEN
                        Z_DIST = DISTANCE( P_LON, P_LAT, TZ_N_LEAF%LON, TZ_N_LEAF%LAT)
                        IF( Z_DIST < Z_CURR_BEST ) THEN
                            Z_CURR_BEST = Z_DIST
                            TP_NN_LEAF => TZ_N_LEAF
                        END IF
                    END IF
                END IF
                TZ_N_LEAF  => TZ_CURRENT
                TZ_CURRENT => TZ_CURRENT%PARENT
            END DO
        END IF

      IF( LHOOK ) CALL DR_HOOK( 'NEAREST_NEIGHBOUR', 1, ZHOOK_HANDLE )

      CONTAINS
        FUNCTION DISTANCE( P_LON1, P_LAT1, P_LON2, P_LAT2 ) RESULT( DST )
          IMPLICIT NONE
            TYPE(T_SINCOS), INTENT( IN ) :: P_LON1, P_LAT1
            TYPE(T_SINCOS), INTENT( IN ) :: P_LON2, P_LAT2
            REAL :: DST

            REAL :: Z_RATIO

            Z_RATIO = P_LAT1%SIN*P_LAT2%SIN + P_LAT1%COS*P_LAT2%COS*(P_LON1%COS*P_LON2%COS + P_LON1%SIN*P_LON2%SIN)

            IF(Z_RATIO > 1) THEN
                DST = 0.
            ELSE
                DST = ACOS(Z_RATIO)*6.378137E+6
                !DST = 1. - Z_RATIO
            END IF
        END FUNCTION DISTANCE
    END SUBROUTINE NEAREST_NEIGHBOUR

    ! Find leaf of the tree, where given point lays, through recursive traversal.
    RECURSIVE SUBROUTINE FIND_NEAR_LEAF( TP_TREE, P_LON, P_LAT, TP_LEAF )
      IMPLICIT NONE
        TYPE(KD_NODE), POINTER, INTENT( IN ) :: TP_TREE
        REAL,          INTENT( IN ) :: P_LON, P_LAT
        TYPE(KD_NODE), POINTER      :: TP_LEAF

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'FIND_NEAR_LEAF', 0, ZHOOK_HANDLE )


        IF( TP_TREE%G_IS_X_SECTION ) THEN
            IF( P_LON < TP_TREE%Z_X_VAL ) THEN
                IF ( .NOT. ASSOCIATED( TP_TREE%LEFT  ) ) THEN
                    TP_LEAF => TP_TREE
                ELSE
                    CALL FIND_NEAR_LEAF( TP_TREE%LEFT, P_LON, P_LAT, TP_LEAF )
                END IF
            ELSE
                IF ( .NOT. ASSOCIATED( TP_TREE%RIGHT ) ) THEN
                    TP_LEAF => TP_TREE
                ELSE
                    CALL FIND_NEAR_LEAF( TP_TREE%RIGHT, P_LON, P_LAT, TP_LEAF )
                END IF
            END IF
        ELSE
            IF( P_LAT < TP_TREE%Z_Y_VAL ) THEN
                IF ( .NOT. ASSOCIATED( TP_TREE%LEFT  ) ) THEN
                    TP_LEAF => TP_TREE
                ELSE
                    CALL FIND_NEAR_LEAF( TP_TREE%LEFT, P_LON, P_LAT, TP_LEAF )
                END IF
            ELSE
                IF ( .NOT. ASSOCIATED( TP_TREE%RIGHT ) ) THEN
                    TP_LEAF => TP_TREE
                ELSE
                    CALL FIND_NEAR_LEAF( TP_TREE%RIGHT, P_LON, P_LAT, TP_LEAF )
                END IF
            END IF
        END IF

        IF( LHOOK ) CALL DR_HOOK( 'FIND_NEAR_LEAF', 1, ZHOOK_HANDLE )
    END SUBROUTINE FIND_NEAR_LEAF

    RECURSIVE SUBROUTINE BUILD_KD_TREE( P_LONS, P_LATS, P_FLD, O_SPLIT_X, TP_PARENT, TP_TREE )
      IMPLICIT NONE
        REAL, INTENT( IN ) :: P_LONS( :            ), &
                              P_LATS( SIZE(P_LONS) ), &
                              P_FLD ( SIZE(P_LONS) )
        LOGICAL, INTENT(IN):: O_SPLIT_X
        TYPE(KD_NODE), POINTER, INTENT(IN) :: TP_PARENT
        TYPE(KD_NODE), POINTER    :: TP_TREE

        TYPE(INDEXED)      :: TZ_IDXS  ( SIZE(P_LONS) )

        INTEGER :: I_LEN, I_MED, I_MED_VAL
        INTEGER :: JI

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'BUILD_KD_TREE', 0, ZHOOK_HANDLE )

        I_LEN = SIZE( P_LONS )

        IF( .NOT. ASSOCIATED(TP_TREE) ) ALLOCATE(TP_TREE)

        !PRINT*, I_LEN
        TP_TREE%G_IS_X_SECTION = O_SPLIT_X
        TP_TREE%PARENT => TP_PARENT

        IF( I_LEN == 1 ) THEN
            TP_TREE%Z_X_VAL = P_LONS(1)
            TP_TREE%Z_Y_VAL = P_LATS(1)
            TP_TREE%Z_F_VAL = P_FLD (1)
        ELSE
            TZ_IDXS%IDX = [(JI,JI=1,I_LEN)]
            IF( O_SPLIT_X ) THEN
                TZ_IDXS%VALUE = P_LONS
            ELSE
                TZ_IDXS%VALUE = P_LATS
            END IF
            CALL QSORT( TZ_IDXS ) ! Sort data coordinates along the splitting axis

            I_MED     = (1 + I_LEN)/2
            I_MED_VAL = TZ_IDXS( I_MED  )%IDX ! Select index of the median value

            TP_TREE%Z_X_VAL        = P_LONS( I_MED_VAL )
            TP_TREE%Z_Y_VAL        = P_LATS( I_MED_VAL )
            TP_TREE%Z_F_VAL        = P_FLD ( I_MED_VAL )

            !print*, i_med, i_len

            IF( I_MED > 1 ) &
                CALL BUILD_KD_TREE( P_LONS( TZ_IDXS( 1:I_MED - 1 )%IDX ),   &
                                    P_LATS( TZ_IDXS( 1:I_MED - 1 )%IDX ),   &
                                    P_FLD ( TZ_IDXS( 1:I_MED - 1 )%IDX ),   &
                                    .NOT. O_SPLIT_X,                        &
                                    TP_TREE,                                &
                                    TP_TREE%LEFT )
            CALL BUILD_KD_TREE( P_LONS( TZ_IDXS( I_MED + 1:I_LEN )%IDX ),   &
                                P_LATS( TZ_IDXS( I_MED + 1:I_LEN )%IDX ),   &
                                P_FLD ( TZ_IDXS( I_MED + 1:I_LEN )%IDX ),   &
                                .NOT. O_SPLIT_X,                            &
                                TP_TREE,                                    &
                                TP_TREE%RIGHT )
        END IF

        TP_TREE%LON = SINCOS(TP_TREE%Z_X_VAL)
        TP_TREE%LAT = SINCOS(TP_TREE%Z_Y_VAL)
        IF( LHOOK ) CALL DR_HOOK( 'BUILD_KD_TREE', 1, ZHOOK_HANDLE )
    END SUBROUTINE BUILD_KD_TREE

    RECURSIVE SUBROUTINE RELEASE_KD_TREE( TP_TREE )
      IMPLICIT NONE
        TYPE( KD_NODE ), POINTER :: TP_TREE

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
        IF( LHOOK ) CALL DR_HOOK( 'RELEASE_KD_TREE', 0, ZHOOK_HANDLE )

        IF(ASSOCIATED(TP_TREE)) THEN
            IF( ASSOCIATED(TP_TREE%LEFT)  ) THEN
                CALL RELEASE_KD_TREE(TP_TREE%LEFT)
                DEALLOCATE(TP_TREE%LEFT)
            END IF
            IF( ASSOCIATED(TP_TREE%RIGHT) ) THEN
                CALL RELEASE_KD_TREE(TP_TREE%RIGHT)
                DEALLOCATE(TP_TREE%RIGHT)
            END IF
        END IF

        IF( LHOOK ) CALL DR_HOOK( 'RELEASE_KD_TREE', 1, ZHOOK_HANDLE )
    END SUBROUTINE RELEASE_KD_TREE

    SUBROUTINE QSORT( IDXS )
      USE, INTRINSIC :: ISO_C_BINDING
      IMPLICIT NONE
        TYPE(INDEXED), INTENT( IN OUT ), TARGET :: IDXS(:)

        INTEGER(C_SIZE_T) :: ELEM_COUNT
        INTEGER(C_SIZE_T) :: ELEM_SIZE

        REAL( KIND = JPRB ) :: ZHOOK_HANDLE

        INTERFACE
          SUBROUTINE QSORT_C(ARRAY,ELEM_COUNT,ELEM_SIZE,COMPARE) BIND(C,NAME="qsort")
            IMPORT
            TYPE   (C_PTR   ), VALUE :: ARRAY
            INTEGER(C_SIZE_T), VALUE :: ELEM_COUNT
            INTEGER(C_SIZE_T), VALUE :: ELEM_SIZE
            TYPE   (C_FUNPTR), VALUE :: COMPARE !int(*compare)(const void *, const void *)
          END SUBROUTINE QSORT_C !standard C library qsort
        END INTERFACE
    
        IF( LHOOK ) CALL DR_HOOK( 'QSORT', 0, ZHOOK_HANDLE )

        ELEM_COUNT = SIZE( IDXS )
        ELEM_SIZE  = 16

        CALL QSORT_C( C_LOC(IDXS(1)), ELEM_COUNT, ELEM_SIZE, C_FUNLOC(COMPAR) )

        IF( LHOOK ) CALL DR_HOOK( 'QSORT', 1, ZHOOK_HANDLE )
    END SUBROUTINE QSORT

    ! Comaparator for standard C library qsort
    FUNCTION COMPAR( A, B ) RESULT(RES) BIND(C)
      USE, INTRINSIC :: ISO_C_BINDING
      IMPLICIT NONE
        TYPE   (C_PTR),VALUE :: A, B
        INTEGER(C_INT)       :: RES

        TYPE(INDEXED), POINTER :: AF, BF

        CALL C_F_POINTER( A, AF )
        CALL C_F_POINTER( B, BF )

        IF ( AF%VALUE <  BF%VALUE ) RES = -1
        IF ( AF%VALUE == BF%VALUE ) RES =  0
        IF ( AF%VALUE >  BF%VALUE ) RES =  1

    END FUNCTION COMPAR
END MODULE NN_EXTRAPOLATE
