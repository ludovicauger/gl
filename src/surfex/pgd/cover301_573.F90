!     #######################
      SUBROUTINE COVER301_573
!     #######################
!
USE MODD_DATA_COVER,     ONLY : XDATA_TOWN, XDATA_NATURE, XDATA_SEA, XDATA_WATER, &
                                 XDATA_VEGTYPE, XDATA_H_TREE,                      &
                                 XDATA_GROUND_DEPTH, XDATA_ROOT_DEPTH,             &
                                 XDATA_Z0_TOWN, XDATA_Z0H_TOWN, XDATA_ALB_ROOF,    &
                                 XDATA_EMIS_ROOF, XDATA_HC_ROOF, XDATA_TC_ROOF,    &
                                 XDATA_D_ROOF, XDATA_ALB_ROAD, XDATA_EMIS_ROAD,    &
                                 XDATA_HC_ROAD, XDATA_TC_ROAD, XDATA_D_ROAD,       &
                                 XDATA_ALB_WALL, XDATA_EMIS_WALL, XDATA_HC_WALL,   &
                                 XDATA_TC_WALL, XDATA_D_WALL, XDATA_BLD_HEIGHT,    &
                                 XDATA_WALL_O_HOR, XDATA_BLD, XDATA_CAN_HW_RATIO,  &
                                 XDATA_H_TRAFFIC, XDATA_LE_TRAFFIC,                &
                                 XDATA_H_INDUSTRY, XDATA_LE_INDUSTRY,              &
                                 TDATA_SEED, TDATA_REAP, XDATA_WATSUP, XDATA_IRRIG,&
                                 XDATA_LAI_ALL_YEARS, LDATA_IRRIG 

USE MODD_DATA_COVER_PAR, ONLY : NVT_NO, NVT_ROCK, NVT_SNOW, NVT_PARK, &
                                 NVT_TREE, NVT_CONI, NVT_EVER, NVT_C3, &
                                 NVT_C4, NVT_IRR, NVT_GRAS, NVT_TROG,  &
                                 JPCOVER 
!
USE MODD_SURF_PAR, ONLY : XUNDEF, NUNDEF
!
USE MODE_COVER_301_573
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
!
!* local variables
!  ---------------
!
!
!------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('COVER301_573',0,ZHOOK_HANDLE)
LDATA_IRRIG = .FALSE.
!
!------------------------------------------------------------------------------
!
!*    1.1    artificial surfaces fraction
!            ----------------------------
!
XDATA_TOWN   (301:) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.2    natural and cultivated surfaces fraction
!            ----------------------------------------
!
XDATA_NATURE (301:) =   0.
!
!-------------------------------------------------------------------------------
!
!*    1.3    inland waters surfaces fraction
!            -------------------------------
!
XDATA_WATER  (301:) = 0.
!
!-------------------------------------------------------------------------------
!
!*    1.4    sea surface fraction
!            --------------------
!
XDATA_SEA  (301:) =  0.
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    2.1    leaf area index
!            ---------------
!
!
XDATA_LAI_ALL_YEARS (:,:,:) = 0.
!
!-------------------------------------------------------------------------------
!
!*    2.2    vegetation type fractions
!            -------------------------
!
XDATA_VEGTYPE(301:,:) = 0.
!
!-------------------------------------------------------------------------------
!
!*    2.3    height of trees (m)
!            ---------------
!
XDATA_H_TREE (301:,:) = 0.
!
!-------------------------------------------------------------------------------
!
!*    2.4    soil layers
!            -----------
!
XDATA_ROOT_DEPTH  (301:,:) = 0.
!
!
XDATA_ROOT_DEPTH  (301:,:) = 0.
!
!-------------------------------------------------------------------------------
!
!*    2.5    seeding & reaping dates
!            -----------------------
!
TDATA_SEED(:,:)%TIME = 0.
TDATA_SEED(:,:)%TDATE%YEAR = 9999
TDATA_SEED(:,:)%TDATE%MONTH= NUNDEF
TDATA_SEED(:,:)%TDATE%DAY  = NUNDEF
!
TDATA_REAP(:,:)%TIME = 0.
TDATA_REAP(:,:)%TDATE%YEAR = 9999
TDATA_REAP(:,:)%TDATE%MONTH= NUNDEF
TDATA_REAP(:,:)%TDATE%DAY  = NUNDEF
!
!-------------------------------------------------------------------------------
!
!*    2.6    water supply & irrigation fraction
!            ----------------------------------
!
XDATA_WATSUP = 0.
!
XDATA_IRRIG = 0.
!
!-------------------------------------------------------------------------------
!
!*    3.     Land-use and vegetation data for each ecoclimap2 cover
!            ------------------------------------------------------
!
CALL COVER301
CALL COVER302
CALL COVER303
CALL COVER304
CALL COVER305
CALL COVER306
CALL COVER307
CALL COVER308
CALL COVER309
CALL COVER310
CALL COVER311
CALL COVER312
CALL COVER313
CALL COVER314
CALL COVER315
CALL COVER316
CALL COVER317
CALL COVER318
CALL COVER319
CALL COVER320
CALL COVER321
CALL COVER322
CALL COVER323
CALL COVER324
CALL COVER325
CALL COVER326
CALL COVER327
CALL COVER328
CALL COVER329
CALL COVER330
CALL COVER331
CALL COVER332
CALL COVER333
CALL COVER334
CALL COVER335
CALL COVER336
CALL COVER337
CALL COVER338
CALL COVER339
CALL COVER340
CALL COVER341
CALL COVER342
CALL COVER343
CALL COVER344
CALL COVER345
CALL COVER346
CALL COVER347
CALL COVER348
CALL COVER349
CALL COVER350
CALL COVER351
CALL COVER352
CALL COVER353
CALL COVER354
CALL COVER355
CALL COVER356
CALL COVER357
CALL COVER358
CALL COVER359
CALL COVER360
CALL COVER361
CALL COVER362
CALL COVER363
CALL COVER364
CALL COVER365
CALL COVER366
CALL COVER367
CALL COVER368
CALL COVER369
CALL COVER370
CALL COVER371
CALL COVER372
CALL COVER373
CALL COVER374
CALL COVER375
CALL COVER376
CALL COVER377
CALL COVER378
CALL COVER379
CALL COVER380
CALL COVER381
CALL COVER382
CALL COVER383
CALL COVER384
CALL COVER385
CALL COVER386
CALL COVER387
CALL COVER388
CALL COVER389
CALL COVER390
CALL COVER391
CALL COVER392
CALL COVER393
CALL COVER394
CALL COVER395
CALL COVER396
CALL COVER397
CALL COVER398
CALL COVER399
CALL COVER400
CALL COVER401
CALL COVER402
CALL COVER403
CALL COVER404
CALL COVER405
CALL COVER406
CALL COVER407
CALL COVER408
CALL COVER409
CALL COVER410
CALL COVER411
CALL COVER412
CALL COVER413
CALL COVER414
CALL COVER415
CALL COVER416
CALL COVER417
CALL COVER418
CALL COVER419
CALL COVER420
CALL COVER421
CALL COVER422
CALL COVER423
CALL COVER424
CALL COVER425
CALL COVER426
CALL COVER427
CALL COVER428
CALL COVER429
CALL COVER430
CALL COVER431
CALL COVER432
CALL COVER433
CALL COVER434
CALL COVER435
CALL COVER436
CALL COVER437
CALL COVER438
CALL COVER439
CALL COVER440
CALL COVER441
CALL COVER442
CALL COVER443
CALL COVER444
CALL COVER445
CALL COVER446
CALL COVER447
CALL COVER448
CALL COVER449
CALL COVER450
CALL COVER451
CALL COVER452
CALL COVER453
CALL COVER454
CALL COVER455
CALL COVER456
CALL COVER457
CALL COVER458
CALL COVER459
CALL COVER460
CALL COVER461
CALL COVER462
CALL COVER463
CALL COVER464
CALL COVER465
CALL COVER466
CALL COVER467
CALL COVER468
CALL COVER469
CALL COVER470
CALL COVER471
CALL COVER472
CALL COVER473
CALL COVER474
CALL COVER475
CALL COVER476
CALL COVER477
CALL COVER478
CALL COVER479
CALL COVER480
CALL COVER481
CALL COVER482
CALL COVER483
CALL COVER484
CALL COVER485
CALL COVER486
CALL COVER487
CALL COVER488
CALL COVER489
CALL COVER490
CALL COVER491
CALL COVER492
CALL COVER493
CALL COVER494
CALL COVER495
CALL COVER496
CALL COVER497
CALL COVER498
CALL COVER499
CALL COVER500
CALL COVER501
CALL COVER502
CALL COVER503
CALL COVER504
CALL COVER505
CALL COVER506
CALL COVER507
CALL COVER508
CALL COVER509
CALL COVER510
CALL COVER511
CALL COVER512
CALL COVER513
CALL COVER514
CALL COVER515
CALL COVER516
CALL COVER517
CALL COVER518
CALL COVER519
CALL COVER520
CALL COVER521
CALL COVER522
CALL COVER523
CALL COVER524
CALL COVER525
CALL COVER526
CALL COVER527
CALL COVER528
CALL COVER529
CALL COVER530
CALL COVER531
CALL COVER532
CALL COVER533
CALL COVER534
CALL COVER535
CALL COVER536
CALL COVER537
CALL COVER538
CALL COVER539
CALL COVER540
CALL COVER541
CALL COVER542
CALL COVER543
CALL COVER544
CALL COVER545
CALL COVER546
CALL COVER547
CALL COVER548
CALL COVER549
CALL COVER550
CALL COVER551
CALL COVER552
CALL COVER553
CALL COVER554
CALL COVER555
CALL COVER556
CALL COVER557
CALL COVER558
CALL COVER559
CALL COVER560
CALL COVER561
CALL COVER562
CALL COVER563
CALL COVER564
CALL COVER565
CALL COVER566
CALL COVER567
CALL COVER568
CALL COVER569
CALL COVER570
CALL COVER571
CALL COVER572
CALL COVER573
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    4.     Urban characteristics (all suburban)
!            ------------------------------------
!
DO ICOVER=301,JPCOVER
  IF (XDATA_TOWN(ICOVER)==0.) CYCLE
!------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    4.1    z0 for artificial surfaces
!            --------------------------
!
  XDATA_Z0_TOWN(ICOVER) =  1.
!
!-------------------------------------------------------------------------------
!
!*    4.2    albedo for artificial surfaces
!            ------------------------------
!
!Oke 81
!
  XDATA_ALB_ROOF(ICOVER) = 0.15
!
  XDATA_ALB_ROAD(ICOVER) = 0.08
!
  XDATA_ALB_WALL(ICOVER) = 0.25
!
!-------------------------------------------------------------------------------
!
!*    4.3    emissivity for artificial surfaces
!            ----------------------------------
!
  XDATA_EMIS_ROOF(ICOVER) = 0.90
!
  XDATA_EMIS_ROAD(ICOVER) = 0.94
!
  XDATA_EMIS_WALL(ICOVER) = 0.85
!
!-------------------------------------------------------------------------------
!
!*    4.4    heat capacity for artificial surfaces
!            -------------------------------------
!
!* roof
!
!* layer 1
  XDATA_HC_ROOF(ICOVER,1) = 1.E6 * 2.11 ! Oke 87   Dense Concrete
!* layer 2
  XDATA_HC_ROOF(ICOVER,2) = 1.E6 * 0.28 ! Oke 87   Aerated Concrete
!* layer 3
  XDATA_HC_ROOF(ICOVER,3) = 1.E6 * 0.29 ! Oke 87   Insulation
!
!
!* road
!
!* layer 1
  XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.94 ! Mills 93  Asphalt
! XDATA_HC_ROAD(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_ROAD(ICOVER,2) = 1.E6 * 1.28 ! Mills 93  Dry soil
!* layer 3
  XDATA_HC_ROAD(ICOVER,3) = 1.E6 * 1.28 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_HC_WALL(ICOVER,1) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 2
  XDATA_HC_WALL(ICOVER,2) = 1.E6 * 1.55 ! Mills 93  Concrete
!* layer 3
  XDATA_HC_WALL(ICOVER,3) = 1.E6 * 0.29 ! 0ke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!*    4.5    thermal conductivity for artificial surfaces
!            --------------------------------------------
!
!* roof
!
!* layer 1
  XDATA_TC_ROOF(ICOVER,1) = 1.51   ! Oke 87    Dense Concrete
!* layer 2
  XDATA_TC_ROOF(ICOVER,2) = 0.08   ! Oke 87    Aerated Concrete
!* layer 3
  XDATA_TC_ROOF(ICOVER,3) = 0.05  ! Oke 87    Insulation
!
!
!* road
!
!* layer 1
  XDATA_TC_ROAD(ICOVER,1) = 0.7454 ! Mills 93  Asphalt
! XDATA_TC_ROAD(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_ROAD(ICOVER,2) = 0.2513 ! Mills 93  Dry soil
!* layer 3
  XDATA_TC_ROAD(ICOVER,3) = 0.2513 ! Mills 93  Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_TC_WALL(ICOVER,1) = 0.9338 ! Mills 93  Concrete
!* layer 2
  XDATA_TC_WALL(ICOVER,2) = 0.9338 ! Mills 93  Concrete
!* layer 3
  XDATA_TC_WALL(ICOVER,3) = 0.05   ! Oke 87    Insulation
!
!-------------------------------------------------------------------------------
!
!
!*    4.6    depth for artificial surfaces layers
!            ------------------------------------
!
!* roof
!
!* layer 1
  XDATA_D_ROOF(ICOVER,1) = 0.05  !           Dense Concrete
!* layer 2
  XDATA_D_ROOF(ICOVER,2) = 0.4   !           Aerated Concrete
!* layer 3
  XDATA_D_ROOF(ICOVER,3) = 0.1   !           Insulation
!
!
!* road
!
!* layer 1
  XDATA_D_ROAD(ICOVER,1) = 0.05  ! Mills 93  Asphalt
! XDATA_D_ROAD(ICOVER,1) = 0.025 ! Mills 93  Concrete
!* layer 2
  XDATA_D_ROAD(ICOVER,2) = 0.1   ! Mills 93  Dry soil
!* layer 3
  XDATA_D_ROAD(ICOVER,3) = 1.    !           Dry soil
!
!
!* wall
!
!* layer 1
  XDATA_D_WALL(ICOVER,1) = 0.02  !           Concrete
!* layer 2
  XDATA_D_WALL(ICOVER,2) = 0.125 ! Mills 93  Concrete
!* layer 3
  XDATA_D_WALL(ICOVER,3) = 0.05  !           Insulation
!
!-------------------------------------------------------------------------------
!
!*    4.7    building height
!            ---------------
!
  XDATA_BLD_HEIGHT(ICOVER) =  10.
!
!-------------------------------------------------------------------------------
!
!*    4.8    building shape
!            --------------
!
  XDATA_WALL_O_HOR(ICOVER) = 0.5
!
!-------------------------------------------------------------------------------
!
!*    4.9   building fraction
!            -----------------
!
  XDATA_BLD(ICOVER) =  0.5
!
!-------------------------------------------------------------------------------
!
!*    4.10  canyon shape
!            ------------
!
  XDATA_CAN_HW_RATIO(ICOVER) = 0.5 * XDATA_WALL_O_HOR(ICOVER) / (1.-XDATA_BLD (ICOVER))
!
!-------------------------------------------------------------------------------
!
!*    4.11  anthropogenic fluxes
!            --------------------
!
  XDATA_H_TRAFFIC  (ICOVER) = 10.
!
  XDATA_LE_TRAFFIC (ICOVER) = 0.
!
  XDATA_H_INDUSTRY (ICOVER) = 5.
!
  XDATA_LE_INDUSTRY(ICOVER) = 0.
!
END DO
IF (LHOOK) CALL DR_HOOK('COVER301_573',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!
END SUBROUTINE COVER301_573
