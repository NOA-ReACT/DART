! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download
!

! Aerosol optical depth of the GOCART aerosol of WRF-Chem, at 355, 500, 532, 550 and 1064 nm:
!
!   GOCART_AOD_*    all tracers of the recipe
!   GOCART_DOD_*    dust            (recipe group DUST)
!   GOCART_SSOD_*   sea salt        (recipe group SEAS)
!   GOCART_BCOD_*   black carbon    (recipe group BC)
!   GOCART_OCOD_*   organic matter  (recipe group OC)
!   GOCART_SUOD_*   sulphate        (recipe group SULFATE)
!   GOCART_NIOD_*   nitrate         (recipe group NITRATE)
!
! each in total, fine mode (_FINE_) and coarse mode (_COARSE_). Which model tracers make up
! each group, and their optics, come from the recipe of gocart_optics_mod (see there). An
! observation of a group the recipe does not have stops the run.

! BEGIN DART PREPROCESS TYPE DEFINITIONS
! GOCART_AOD_355nm,          QTY_AOD
! GOCART_AOD_500nm,          QTY_AOD
! GOCART_AOD_532nm,          QTY_AOD
! GOCART_AOD_550nm,          QTY_AOD
! GOCART_AOD_1064nm,         QTY_AOD
! GOCART_AOD_FINE_355nm,     QTY_AOD
! GOCART_AOD_FINE_500nm,     QTY_AOD
! GOCART_AOD_FINE_532nm,     QTY_AOD
! GOCART_AOD_FINE_550nm,     QTY_AOD
! GOCART_AOD_FINE_1064nm,    QTY_AOD
! GOCART_AOD_COARSE_355nm,   QTY_AOD
! GOCART_AOD_COARSE_500nm,   QTY_AOD
! GOCART_AOD_COARSE_532nm,   QTY_AOD
! GOCART_AOD_COARSE_550nm,   QTY_AOD
! GOCART_AOD_COARSE_1064nm,  QTY_AOD
! GOCART_DOD_355nm,          QTY_AOD
! GOCART_DOD_500nm,          QTY_AOD
! GOCART_DOD_532nm,          QTY_AOD
! GOCART_DOD_550nm,          QTY_AOD
! GOCART_DOD_1064nm,         QTY_AOD
! GOCART_DOD_FINE_355nm,     QTY_AOD
! GOCART_DOD_FINE_500nm,     QTY_AOD
! GOCART_DOD_FINE_532nm,     QTY_AOD
! GOCART_DOD_FINE_550nm,     QTY_AOD
! GOCART_DOD_FINE_1064nm,    QTY_AOD
! GOCART_DOD_COARSE_355nm,   QTY_AOD
! GOCART_DOD_COARSE_500nm,   QTY_AOD
! GOCART_DOD_COARSE_532nm,   QTY_AOD
! GOCART_DOD_COARSE_550nm,   QTY_AOD
! GOCART_DOD_COARSE_1064nm,  QTY_AOD
! GOCART_SSOD_355nm,         QTY_AOD
! GOCART_SSOD_500nm,         QTY_AOD
! GOCART_SSOD_532nm,         QTY_AOD
! GOCART_SSOD_550nm,         QTY_AOD
! GOCART_SSOD_1064nm,        QTY_AOD
! GOCART_SSOD_FINE_355nm,    QTY_AOD
! GOCART_SSOD_FINE_500nm,    QTY_AOD
! GOCART_SSOD_FINE_532nm,    QTY_AOD
! GOCART_SSOD_FINE_550nm,    QTY_AOD
! GOCART_SSOD_FINE_1064nm,   QTY_AOD
! GOCART_SSOD_COARSE_355nm,  QTY_AOD
! GOCART_SSOD_COARSE_500nm,  QTY_AOD
! GOCART_SSOD_COARSE_532nm,  QTY_AOD
! GOCART_SSOD_COARSE_550nm,  QTY_AOD
! GOCART_SSOD_COARSE_1064nm, QTY_AOD
! GOCART_BCOD_355nm,         QTY_AOD
! GOCART_BCOD_500nm,         QTY_AOD
! GOCART_BCOD_532nm,         QTY_AOD
! GOCART_BCOD_550nm,         QTY_AOD
! GOCART_BCOD_1064nm,        QTY_AOD
! GOCART_BCOD_FINE_355nm,    QTY_AOD
! GOCART_BCOD_FINE_500nm,    QTY_AOD
! GOCART_BCOD_FINE_532nm,    QTY_AOD
! GOCART_BCOD_FINE_550nm,    QTY_AOD
! GOCART_BCOD_FINE_1064nm,   QTY_AOD
! GOCART_BCOD_COARSE_355nm,  QTY_AOD
! GOCART_BCOD_COARSE_500nm,  QTY_AOD
! GOCART_BCOD_COARSE_532nm,  QTY_AOD
! GOCART_BCOD_COARSE_550nm,  QTY_AOD
! GOCART_BCOD_COARSE_1064nm, QTY_AOD
! GOCART_OCOD_355nm,         QTY_AOD
! GOCART_OCOD_500nm,         QTY_AOD
! GOCART_OCOD_532nm,         QTY_AOD
! GOCART_OCOD_550nm,         QTY_AOD
! GOCART_OCOD_1064nm,        QTY_AOD
! GOCART_OCOD_FINE_355nm,    QTY_AOD
! GOCART_OCOD_FINE_500nm,    QTY_AOD
! GOCART_OCOD_FINE_532nm,    QTY_AOD
! GOCART_OCOD_FINE_550nm,    QTY_AOD
! GOCART_OCOD_FINE_1064nm,   QTY_AOD
! GOCART_OCOD_COARSE_355nm,  QTY_AOD
! GOCART_OCOD_COARSE_500nm,  QTY_AOD
! GOCART_OCOD_COARSE_532nm,  QTY_AOD
! GOCART_OCOD_COARSE_550nm,  QTY_AOD
! GOCART_OCOD_COARSE_1064nm, QTY_AOD
! GOCART_SUOD_355nm,         QTY_AOD
! GOCART_SUOD_500nm,         QTY_AOD
! GOCART_SUOD_532nm,         QTY_AOD
! GOCART_SUOD_550nm,         QTY_AOD
! GOCART_SUOD_1064nm,        QTY_AOD
! GOCART_SUOD_FINE_355nm,    QTY_AOD
! GOCART_SUOD_FINE_500nm,    QTY_AOD
! GOCART_SUOD_FINE_532nm,    QTY_AOD
! GOCART_SUOD_FINE_550nm,    QTY_AOD
! GOCART_SUOD_FINE_1064nm,   QTY_AOD
! GOCART_SUOD_COARSE_355nm,  QTY_AOD
! GOCART_SUOD_COARSE_500nm,  QTY_AOD
! GOCART_SUOD_COARSE_532nm,  QTY_AOD
! GOCART_SUOD_COARSE_550nm,  QTY_AOD
! GOCART_SUOD_COARSE_1064nm, QTY_AOD
! GOCART_NIOD_355nm,         QTY_AOD
! GOCART_NIOD_500nm,         QTY_AOD
! GOCART_NIOD_532nm,         QTY_AOD
! GOCART_NIOD_550nm,         QTY_AOD
! GOCART_NIOD_1064nm,        QTY_AOD
! GOCART_NIOD_FINE_355nm,    QTY_AOD
! GOCART_NIOD_FINE_500nm,    QTY_AOD
! GOCART_NIOD_FINE_532nm,    QTY_AOD
! GOCART_NIOD_FINE_550nm,    QTY_AOD
! GOCART_NIOD_FINE_1064nm,   QTY_AOD
! GOCART_NIOD_COARSE_355nm,  QTY_AOD
! GOCART_NIOD_COARSE_500nm,  QTY_AOD
! GOCART_NIOD_COARSE_532nm,  QTY_AOD
! GOCART_NIOD_COARSE_550nm,  QTY_AOD
! GOCART_NIOD_COARSE_1064nm, QTY_AOD
! END DART PREPROCESS TYPE DEFINITIONS

! BEGIN DART PREPROCESS USE OF SPECIAL OBS_DEF MODULE
!   use obs_def_GOCART_AOD_mod, only : get_aod, &
!      AOD_MODE_TOTAL, AOD_MODE_FINE, AOD_MODE_COARSE
! END DART PREPROCESS USE OF SPECIAL OBS_DEF MODULE


! BEGIN DART PREPROCESS GET_EXPECTED_OBS_FROM_DEF
!      case(GOCART_AOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_AOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, '', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_DOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, 'DUST', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SSOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, 'SEAS', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_BCOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, 'BC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_OCOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, 'OC', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_SUOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, 'SULFATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_355nm)
!         call get_aod(355, AOD_MODE_TOTAL, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_500nm)
!         call get_aod(500, AOD_MODE_TOTAL, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_532nm)
!         call get_aod(532, AOD_MODE_TOTAL, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_550nm)
!         call get_aod(550, AOD_MODE_TOTAL, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_1064nm)
!         call get_aod(1064, AOD_MODE_TOTAL, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_FINE_355nm)
!         call get_aod(355, AOD_MODE_FINE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_FINE_500nm)
!         call get_aod(500, AOD_MODE_FINE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_FINE_532nm)
!         call get_aod(532, AOD_MODE_FINE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_FINE_550nm)
!         call get_aod(550, AOD_MODE_FINE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_FINE_1064nm)
!         call get_aod(1064, AOD_MODE_FINE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_COARSE_355nm)
!         call get_aod(355, AOD_MODE_COARSE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_COARSE_500nm)
!         call get_aod(500, AOD_MODE_COARSE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_COARSE_532nm)
!         call get_aod(532, AOD_MODE_COARSE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_COARSE_550nm)
!         call get_aod(550, AOD_MODE_COARSE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
!      case(GOCART_NIOD_COARSE_1064nm)
!         call get_aod(1064, AOD_MODE_COARSE, 'NITRATE', &
!            state_handle, ens_size, location, obs_def%key, expected_obs, istatus)
! END DART PREPROCESS GET_EXPECTED_OBS_FROM_DEF

! BEGIN DART PREPROCESS READ_OBS_DEF
!   case(GOCART_AOD_355nm, GOCART_AOD_500nm, GOCART_AOD_532nm, &
!        GOCART_AOD_550nm, GOCART_AOD_1064nm, GOCART_AOD_FINE_355nm, &
!        GOCART_AOD_FINE_500nm, GOCART_AOD_FINE_532nm, GOCART_AOD_FINE_550nm, &
!        GOCART_AOD_FINE_1064nm, GOCART_AOD_COARSE_355nm, GOCART_AOD_COARSE_500nm, &
!        GOCART_AOD_COARSE_532nm, GOCART_AOD_COARSE_550nm, GOCART_AOD_COARSE_1064nm, &
!        GOCART_DOD_355nm, GOCART_DOD_500nm, GOCART_DOD_532nm, &
!        GOCART_DOD_550nm, GOCART_DOD_1064nm, GOCART_DOD_FINE_355nm, &
!        GOCART_DOD_FINE_500nm, GOCART_DOD_FINE_532nm, GOCART_DOD_FINE_550nm, &
!        GOCART_DOD_FINE_1064nm, GOCART_DOD_COARSE_355nm, GOCART_DOD_COARSE_500nm, &
!        GOCART_DOD_COARSE_532nm, GOCART_DOD_COARSE_550nm, GOCART_DOD_COARSE_1064nm, &
!        GOCART_SSOD_355nm, GOCART_SSOD_500nm, GOCART_SSOD_532nm, &
!        GOCART_SSOD_550nm, GOCART_SSOD_1064nm, GOCART_SSOD_FINE_355nm, &
!        GOCART_SSOD_FINE_500nm, GOCART_SSOD_FINE_532nm, GOCART_SSOD_FINE_550nm, &
!        GOCART_SSOD_FINE_1064nm, GOCART_SSOD_COARSE_355nm, GOCART_SSOD_COARSE_500nm, &
!        GOCART_SSOD_COARSE_532nm, GOCART_SSOD_COARSE_550nm, GOCART_SSOD_COARSE_1064nm, &
!        GOCART_BCOD_355nm, GOCART_BCOD_500nm, GOCART_BCOD_532nm, &
!        GOCART_BCOD_550nm, GOCART_BCOD_1064nm, GOCART_BCOD_FINE_355nm, &
!        GOCART_BCOD_FINE_500nm, GOCART_BCOD_FINE_532nm, GOCART_BCOD_FINE_550nm, &
!        GOCART_BCOD_FINE_1064nm, GOCART_BCOD_COARSE_355nm, GOCART_BCOD_COARSE_500nm, &
!        GOCART_BCOD_COARSE_532nm, GOCART_BCOD_COARSE_550nm, GOCART_BCOD_COARSE_1064nm, &
!        GOCART_OCOD_355nm, GOCART_OCOD_500nm, GOCART_OCOD_532nm, &
!        GOCART_OCOD_550nm, GOCART_OCOD_1064nm, GOCART_OCOD_FINE_355nm, &
!        GOCART_OCOD_FINE_500nm, GOCART_OCOD_FINE_532nm, GOCART_OCOD_FINE_550nm, &
!        GOCART_OCOD_FINE_1064nm, GOCART_OCOD_COARSE_355nm, GOCART_OCOD_COARSE_500nm, &
!        GOCART_OCOD_COARSE_532nm, GOCART_OCOD_COARSE_550nm, GOCART_OCOD_COARSE_1064nm, &
!        GOCART_SUOD_355nm, GOCART_SUOD_500nm, GOCART_SUOD_532nm, &
!        GOCART_SUOD_550nm, GOCART_SUOD_1064nm, GOCART_SUOD_FINE_355nm, &
!        GOCART_SUOD_FINE_500nm, GOCART_SUOD_FINE_532nm, GOCART_SUOD_FINE_550nm, &
!        GOCART_SUOD_FINE_1064nm, GOCART_SUOD_COARSE_355nm, GOCART_SUOD_COARSE_500nm, &
!        GOCART_SUOD_COARSE_532nm, GOCART_SUOD_COARSE_550nm, GOCART_SUOD_COARSE_1064nm, &
!        GOCART_NIOD_355nm, GOCART_NIOD_500nm, GOCART_NIOD_532nm, &
!        GOCART_NIOD_550nm, GOCART_NIOD_1064nm, GOCART_NIOD_FINE_355nm, &
!        GOCART_NIOD_FINE_500nm, GOCART_NIOD_FINE_532nm, GOCART_NIOD_FINE_550nm, &
!        GOCART_NIOD_FINE_1064nm, GOCART_NIOD_COARSE_355nm, GOCART_NIOD_COARSE_500nm, &
!        GOCART_NIOD_COARSE_532nm, GOCART_NIOD_COARSE_550nm, GOCART_NIOD_COARSE_1064nm)
!      continue
! END DART PREPROCESS READ_OBS_DEF


! BEGIN DART PREPROCESS WRITE_OBS_DEF
!   case(GOCART_AOD_355nm, GOCART_AOD_500nm, GOCART_AOD_532nm, &
!        GOCART_AOD_550nm, GOCART_AOD_1064nm, GOCART_AOD_FINE_355nm, &
!        GOCART_AOD_FINE_500nm, GOCART_AOD_FINE_532nm, GOCART_AOD_FINE_550nm, &
!        GOCART_AOD_FINE_1064nm, GOCART_AOD_COARSE_355nm, GOCART_AOD_COARSE_500nm, &
!        GOCART_AOD_COARSE_532nm, GOCART_AOD_COARSE_550nm, GOCART_AOD_COARSE_1064nm, &
!        GOCART_DOD_355nm, GOCART_DOD_500nm, GOCART_DOD_532nm, &
!        GOCART_DOD_550nm, GOCART_DOD_1064nm, GOCART_DOD_FINE_355nm, &
!        GOCART_DOD_FINE_500nm, GOCART_DOD_FINE_532nm, GOCART_DOD_FINE_550nm, &
!        GOCART_DOD_FINE_1064nm, GOCART_DOD_COARSE_355nm, GOCART_DOD_COARSE_500nm, &
!        GOCART_DOD_COARSE_532nm, GOCART_DOD_COARSE_550nm, GOCART_DOD_COARSE_1064nm, &
!        GOCART_SSOD_355nm, GOCART_SSOD_500nm, GOCART_SSOD_532nm, &
!        GOCART_SSOD_550nm, GOCART_SSOD_1064nm, GOCART_SSOD_FINE_355nm, &
!        GOCART_SSOD_FINE_500nm, GOCART_SSOD_FINE_532nm, GOCART_SSOD_FINE_550nm, &
!        GOCART_SSOD_FINE_1064nm, GOCART_SSOD_COARSE_355nm, GOCART_SSOD_COARSE_500nm, &
!        GOCART_SSOD_COARSE_532nm, GOCART_SSOD_COARSE_550nm, GOCART_SSOD_COARSE_1064nm, &
!        GOCART_BCOD_355nm, GOCART_BCOD_500nm, GOCART_BCOD_532nm, &
!        GOCART_BCOD_550nm, GOCART_BCOD_1064nm, GOCART_BCOD_FINE_355nm, &
!        GOCART_BCOD_FINE_500nm, GOCART_BCOD_FINE_532nm, GOCART_BCOD_FINE_550nm, &
!        GOCART_BCOD_FINE_1064nm, GOCART_BCOD_COARSE_355nm, GOCART_BCOD_COARSE_500nm, &
!        GOCART_BCOD_COARSE_532nm, GOCART_BCOD_COARSE_550nm, GOCART_BCOD_COARSE_1064nm, &
!        GOCART_OCOD_355nm, GOCART_OCOD_500nm, GOCART_OCOD_532nm, &
!        GOCART_OCOD_550nm, GOCART_OCOD_1064nm, GOCART_OCOD_FINE_355nm, &
!        GOCART_OCOD_FINE_500nm, GOCART_OCOD_FINE_532nm, GOCART_OCOD_FINE_550nm, &
!        GOCART_OCOD_FINE_1064nm, GOCART_OCOD_COARSE_355nm, GOCART_OCOD_COARSE_500nm, &
!        GOCART_OCOD_COARSE_532nm, GOCART_OCOD_COARSE_550nm, GOCART_OCOD_COARSE_1064nm, &
!        GOCART_SUOD_355nm, GOCART_SUOD_500nm, GOCART_SUOD_532nm, &
!        GOCART_SUOD_550nm, GOCART_SUOD_1064nm, GOCART_SUOD_FINE_355nm, &
!        GOCART_SUOD_FINE_500nm, GOCART_SUOD_FINE_532nm, GOCART_SUOD_FINE_550nm, &
!        GOCART_SUOD_FINE_1064nm, GOCART_SUOD_COARSE_355nm, GOCART_SUOD_COARSE_500nm, &
!        GOCART_SUOD_COARSE_532nm, GOCART_SUOD_COARSE_550nm, GOCART_SUOD_COARSE_1064nm, &
!        GOCART_NIOD_355nm, GOCART_NIOD_500nm, GOCART_NIOD_532nm, &
!        GOCART_NIOD_550nm, GOCART_NIOD_1064nm, GOCART_NIOD_FINE_355nm, &
!        GOCART_NIOD_FINE_500nm, GOCART_NIOD_FINE_532nm, GOCART_NIOD_FINE_550nm, &
!        GOCART_NIOD_FINE_1064nm, GOCART_NIOD_COARSE_355nm, GOCART_NIOD_COARSE_500nm, &
!        GOCART_NIOD_COARSE_532nm, GOCART_NIOD_COARSE_550nm, GOCART_NIOD_COARSE_1064nm)
!      continue
! END DART PREPROCESS WRITE_OBS_DEF


! BEGIN DART PREPROCESS INTERACTIVE_OBS_DEF
!   case(GOCART_AOD_355nm, GOCART_AOD_500nm, GOCART_AOD_532nm, &
!        GOCART_AOD_550nm, GOCART_AOD_1064nm, GOCART_AOD_FINE_355nm, &
!        GOCART_AOD_FINE_500nm, GOCART_AOD_FINE_532nm, GOCART_AOD_FINE_550nm, &
!        GOCART_AOD_FINE_1064nm, GOCART_AOD_COARSE_355nm, GOCART_AOD_COARSE_500nm, &
!        GOCART_AOD_COARSE_532nm, GOCART_AOD_COARSE_550nm, GOCART_AOD_COARSE_1064nm, &
!        GOCART_DOD_355nm, GOCART_DOD_500nm, GOCART_DOD_532nm, &
!        GOCART_DOD_550nm, GOCART_DOD_1064nm, GOCART_DOD_FINE_355nm, &
!        GOCART_DOD_FINE_500nm, GOCART_DOD_FINE_532nm, GOCART_DOD_FINE_550nm, &
!        GOCART_DOD_FINE_1064nm, GOCART_DOD_COARSE_355nm, GOCART_DOD_COARSE_500nm, &
!        GOCART_DOD_COARSE_532nm, GOCART_DOD_COARSE_550nm, GOCART_DOD_COARSE_1064nm, &
!        GOCART_SSOD_355nm, GOCART_SSOD_500nm, GOCART_SSOD_532nm, &
!        GOCART_SSOD_550nm, GOCART_SSOD_1064nm, GOCART_SSOD_FINE_355nm, &
!        GOCART_SSOD_FINE_500nm, GOCART_SSOD_FINE_532nm, GOCART_SSOD_FINE_550nm, &
!        GOCART_SSOD_FINE_1064nm, GOCART_SSOD_COARSE_355nm, GOCART_SSOD_COARSE_500nm, &
!        GOCART_SSOD_COARSE_532nm, GOCART_SSOD_COARSE_550nm, GOCART_SSOD_COARSE_1064nm, &
!        GOCART_BCOD_355nm, GOCART_BCOD_500nm, GOCART_BCOD_532nm, &
!        GOCART_BCOD_550nm, GOCART_BCOD_1064nm, GOCART_BCOD_FINE_355nm, &
!        GOCART_BCOD_FINE_500nm, GOCART_BCOD_FINE_532nm, GOCART_BCOD_FINE_550nm, &
!        GOCART_BCOD_FINE_1064nm, GOCART_BCOD_COARSE_355nm, GOCART_BCOD_COARSE_500nm, &
!        GOCART_BCOD_COARSE_532nm, GOCART_BCOD_COARSE_550nm, GOCART_BCOD_COARSE_1064nm, &
!        GOCART_OCOD_355nm, GOCART_OCOD_500nm, GOCART_OCOD_532nm, &
!        GOCART_OCOD_550nm, GOCART_OCOD_1064nm, GOCART_OCOD_FINE_355nm, &
!        GOCART_OCOD_FINE_500nm, GOCART_OCOD_FINE_532nm, GOCART_OCOD_FINE_550nm, &
!        GOCART_OCOD_FINE_1064nm, GOCART_OCOD_COARSE_355nm, GOCART_OCOD_COARSE_500nm, &
!        GOCART_OCOD_COARSE_532nm, GOCART_OCOD_COARSE_550nm, GOCART_OCOD_COARSE_1064nm, &
!        GOCART_SUOD_355nm, GOCART_SUOD_500nm, GOCART_SUOD_532nm, &
!        GOCART_SUOD_550nm, GOCART_SUOD_1064nm, GOCART_SUOD_FINE_355nm, &
!        GOCART_SUOD_FINE_500nm, GOCART_SUOD_FINE_532nm, GOCART_SUOD_FINE_550nm, &
!        GOCART_SUOD_FINE_1064nm, GOCART_SUOD_COARSE_355nm, GOCART_SUOD_COARSE_500nm, &
!        GOCART_SUOD_COARSE_532nm, GOCART_SUOD_COARSE_550nm, GOCART_SUOD_COARSE_1064nm, &
!        GOCART_NIOD_355nm, GOCART_NIOD_500nm, GOCART_NIOD_532nm, &
!        GOCART_NIOD_550nm, GOCART_NIOD_1064nm, GOCART_NIOD_FINE_355nm, &
!        GOCART_NIOD_FINE_500nm, GOCART_NIOD_FINE_532nm, GOCART_NIOD_FINE_550nm, &
!        GOCART_NIOD_FINE_1064nm, GOCART_NIOD_COARSE_355nm, GOCART_NIOD_COARSE_500nm, &
!        GOCART_NIOD_COARSE_532nm, GOCART_NIOD_COARSE_550nm, GOCART_NIOD_COARSE_1064nm)
!      continue
! END DART PREPROCESS INTERACTIVE_OBS_DEF

! BEGIN DART PREPROCESS MODULE CODE
module obs_def_GOCART_AOD_mod

   use types_mod, only : r8, MISSING_R8
   use utilities_mod, only : register_module, error_handler, E_ERR, E_MSG, &
      find_namelist_in_file, check_namelist_read, NAMELIST_NOT_PRESENT, &
      do_nml_file, do_nml_term, nmlfileunit
   use location_mod, only : location_type, set_location, get_location, VERTISLEVEL
   use obs_kind_mod, only : QTY_DENSITY, QTY_GEOPOTENTIAL_HEIGHT
   use assim_model_mod, only : interpolate
   use obs_def_utilities_mod, only : track_status
   use ensemble_manager_mod, only : ensemble_type
   use gocart_optics_mod, only : gocart_optics_init, get_num_tracers, get_tracer_qty, &
      tracer_in_group, recipe_has_group, get_tracer_optics, &
      optics_need_humidity, optics_have_fine_fraction, get_expected_relative_humidity

   implicit none
   private

   public :: get_aod, AOD_MODE_TOTAL, AOD_MODE_FINE, AOD_MODE_COARSE

   ! AOD modes: how much of each tracer's extinction contributes to the AOD.
   !   TOTAL  - all of it
   !   FINE   - the share of it coming from particles below the ambient-size cutoff the optical
   !            properties table was built with, i.e. the table's fine_fraction[1]
   !   COARSE - the remainder
   ! Every tracer contributes to every mode: the fine fraction of a bin is generally neither 0
   ! nor 1, and for the hygroscopic species it follows the ambient growth of the particles.
   integer, parameter :: AOD_MODE_TOTAL  = 0
   integer, parameter :: AOD_MODE_FINE   = 1
   integer, parameter :: AOD_MODE_COARSE = 2

   ! Give up looking for the model top after this many levels
   integer, parameter :: MAX_MODEL_LEVELS = 500

! version controlled file description for error handling, do not edit
   character(len=256), parameter :: source   = "$URL$"
   character(len=32 ), parameter :: revision = "$Revision$"
   character(len=128), parameter :: revdate  = "$Date$"

   character(len=512) :: string1
   logical, save      :: module_initialized = .false.

   ! Namelist
   logical :: debug = .false.

   namelist /obs_def_GOCART_AOD_nml/ debug

contains

   ! Reads the namelist and the recipe and optical properties
   subroutine initialize_module()
      integer :: iunit, io

      if (module_initialized) return
      module_initialized = .true.

      call register_module(source, revision, revdate)

      call find_namelist_in_file('input.nml', 'obs_def_GOCART_AOD_nml', iunit, optional_nml = .true.)
      if (iunit /= NAMELIST_NOT_PRESENT) then
         read(iunit, nml = obs_def_GOCART_AOD_nml, iostat = io)
         call check_namelist_read(iunit, io, 'obs_def_GOCART_AOD_nml')
      endif
      if (do_nml_file()) write(nmlfileunit, nml = obs_def_GOCART_AOD_nml)
      if (do_nml_term()) write(     *     , nml = obs_def_GOCART_AOD_nml)

      call gocart_optics_init()
   end subroutine initialize_module

   ! Forward model for Aerosol Optical Depth (AOD)
   ! `wavelength` [nm] has to be one of the wavelengths of the optical properties table
   ! `aod_mode` selects how much of each tracer contributes (see the AOD_MODE_* parameters)
   ! `group` selects which tracers contribute: those of that group of the recipe, or all of
   ! them for a blank group
   subroutine get_aod(wavelength, aod_mode, group, state_handle, ens_size, location, key, aod, istatus)
      integer, intent(in) :: wavelength
      integer, intent(in) :: aod_mode
      character(len=*), intent(in) :: group
      type(ensemble_type), intent(in) :: state_handle
      integer, intent(in) :: ens_size
      type(location_type), intent(in) :: location
      integer, intent(in) :: key
      real(r8), intent(inout) :: aod(ens_size)
      integer, intent(out) :: istatus(ens_size)

      type(location_type) :: vert_location

      integer :: model_levels, current_level, itracer
      logical :: return_now
      integer :: this_istatus(ens_size)

      ! Storage for model variables, all (ens_size, model_levels)
      real(r8), allocatable :: level_heights(:, :), rho(:, :), rh(:, :), extinctions(:, :)

      real(r8), dimension(ens_size) :: concentration, ext_eff, fine_eff, ext, &
                                       layer_thickness, layer_extinction

      call initialize_module()

      select case (aod_mode)
      case (AOD_MODE_TOTAL)
         continue
      case (AOD_MODE_FINE, AOD_MODE_COARSE)
         if (.not. optics_have_fine_fraction()) then
            write(string1, *) 'The fine and coarse mode AODs need the fine_fraction[1] column ' // &
                              'of the optical properties table, which this one does not have'
            call error_handler(E_ERR, 'get_aod', string1, source, revision, revdate)
         endif
      case default
         write(string1, *) 'Unknown aod_mode ', aod_mode
         call error_handler(E_ERR, 'get_aod', string1, source, revision, revdate)
      end select

      if (.not. recipe_has_group(group)) then
         write(string1, *) 'The recipe of gocart_optics_nml has no tracers of group "' // &
                           trim(group) // '"'
         call error_handler(E_ERR, 'get_aod', string1, source, revision, revdate)
      endif

      ! Determine how many levels the model has. This leaves the istatus of the interpolation
      ! that ran off the top of the model behind, so zero it before track_status(), which reads
      ! istatus before it writes it.
      ! Model levels are VERTISLEVEL 1, 2, ..., the mass levels of the model, bottom up: the
      ! column is integrated from the lowest mass level up, like the python operator does.
      ! VERTISLEVEL 0 is not a model level (in WRF it lands below the lowest mass level, half
      ! way to the ground, and used to add a spurious layer there).
      call determine_model_levels(location, state_handle, ens_size, MAX_MODEL_LEVELS, &
                                  get_tracer_qty(1), model_levels, istatus)
      istatus(:) = 0

      allocate(level_heights(ens_size, model_levels), rho(ens_size, model_levels), &
               rh(ens_size, model_levels), extinctions(ens_size, model_levels))
      level_heights(:, :) = MISSING_R8
      rho(:, :) = MISSING_R8
      rh(:, :) = 0.0_r8
      extinctions(:, :) = 0.0_r8

      ! Get the geopotential height of each model level
      call get_model_heights(state_handle, ens_size, location, model_levels, level_heights, &
                             this_istatus)

      ! Get model density for all levels
      do current_level = 1, model_levels
         call make_location_vertislevel(location, vert_location, real(current_level, r8))
         call interpolate(state_handle, ens_size, vert_location, QTY_DENSITY, &
                          rho(:, current_level), this_istatus)
         call track_status(ens_size, this_istatus, aod, istatus, return_now)
         if (return_now) return
      end do

      ! The relative humidity, but only if some optics of the recipe grow with it
      if (optics_need_humidity()) then
         do current_level = 1, model_levels
            call make_location_vertislevel(location, vert_location, real(current_level, r8))
            call get_expected_relative_humidity(state_handle, ens_size, vert_location, &
                                                rh(:, current_level), this_istatus)
            call track_status(ens_size, this_istatus, aod, istatus, return_now)
            if (return_now) return
         end do
      endif

      ! Build the extinction profile, one tracer at a time
      do itracer = 1, get_num_tracers()
         if (.not. tracer_in_group(itracer, group)) cycle

         do current_level = 1, model_levels
            ! Get the mixing ratio of this tracer
            call make_location_vertislevel(location, vert_location, real(current_level, r8))
            call interpolate(state_handle, ens_size, vert_location, get_tracer_qty(itracer), &
                             concentration, this_istatus)
            call track_status(ens_size, this_istatus, aod, istatus, return_now)
            if (return_now) return

            ! Multiply with density to get a concentration, ug/kg -> kg/m^3, which is what the
            ! efficiencies expect
            concentration = concentration * rho(:, current_level) * 1.0e-9_r8

            ! Attribute this tracer's extinction to the requested size mode. The fine and the
            ! coarse mode stay exactly additive by taking the coarse part as the remainder.
            if (aod_mode == AOD_MODE_TOTAL) then
               call get_tracer_optics(wavelength, itracer, rh(:, current_level), ext_eff)
               ext = concentration * ext_eff ! m^2/kg * kg/m^3 -> 1/m
            else
               call get_tracer_optics(wavelength, itracer, rh(:, current_level), ext_eff, &
                                      fine_eff = fine_eff)
               if (aod_mode == AOD_MODE_FINE) then
                  ext = concentration * fine_eff
               else
                  ext = concentration * ext_eff - concentration * fine_eff
               endif
            endif

            extinctions(:, current_level) = extinctions(:, current_level) + ext
         end do
      end do

      ! To compute AOD, integrate the extinction over all levels
      aod = 0.0_r8
      do current_level = 1, model_levels - 1
         layer_thickness  = level_heights(:, current_level + 1) - level_heights(:, current_level)
         layer_extinction = (extinctions(:, current_level + 1) + &
                             extinctions(:, current_level)) / 2.0_r8
         aod = aod + layer_extinction * layer_thickness
      end do
      where (istatus /= 0) aod = MISSING_R8

      if (debug) write(*, *) 'AOD (', trim(group), '): ', aod
   end subroutine get_aod

   ! Finds out how many vertical levels the model has
   ! This is done by calling interpolate() for quantity `qty` (a 3D field on mass levels) with
   ! VERTISLEVEL locations 1, 2, ... until it errors out. WRF's model_mod interpolates between
   ! level k and k + 1 and so rejects its top mass level: that one is left out of the column
   ! (at ~20 km it holds next to no aerosol).
   ! If the level count exceeds `max_levels`, that is the returned value.
   ! Inspiration: https://docs.dart.ucar.edu/en/latest/guide/forward_operator.html#summing-or-integrating-a-column-value
   ! istatus values:
   ! 0: No error
   ! 999: Max levels reached without finding model top
   ! The rest of the values are passed from the interpolate() call
   subroutine determine_model_levels(location, state_handle, ens_size, max_levels, qty, levels_found, istatus)
      type(location_type), intent(in) :: location
      type(ensemble_type), intent(in) :: state_handle
      integer, intent(in) :: ens_size
      integer, intent(in) :: max_levels
      integer, intent(in) :: qty
      integer, intent(out) :: levels_found
      integer, intent(out) :: istatus(ens_size)

      integer :: level
      type(location_type) :: vert_location
      real(r8), dimension(ens_size) :: interp_val
      logical :: has_error

      levels_found = 0
      has_error = .false.

      do level = 1, max_levels
         call make_location_vertislevel(location, vert_location, real(level, r8))
         call interpolate(state_handle, ens_size, vert_location, qty, interp_val, istatus)

         if (all(istatus == 0)) then
            ! Valid interpolation at this level
            levels_found = levels_found + 1
         else if (all(istatus == 2)) then
            ! Reached the end of available levels
            exit
         else
            ! Encountered an error
            has_error = .true.
            exit
         end if
      end do

      ! Write a warning if max_levels is reached
      if (levels_found == max_levels) then
         write(string1, *) 'Reached max_levels without finding an error'
      end if

      if (has_error) then
         print*, 'Error encountered during level detection'
         print*, 'Levels found: ', levels_found
         print*, 'istatus: ', istatus
         write(string1, *) 'Error in vertical level detection'
      end if
   end subroutine determine_model_levels

   ! Get the geopotential height of each model level, for each ensemble member.
   ! This is done by interpolating the geopotential height at the given location and for all model levels.
   ! The return array (`level_heights`) should be of dimenions (ens_size, model_levels).
   subroutine get_model_heights(state_handle, ens_size, location, model_levels, level_heights, istatus)
      type(ensemble_type), intent(in) :: state_handle
      integer, intent(in) :: ens_size
      type(location_type), intent(in) :: location
      integer, intent(in) :: model_levels
      real(r8), intent(out) :: level_heights(ens_size, model_levels)
      integer, intent(out) :: istatus(ens_size)

      integer :: current_level
      type(location_type) :: vert_location
      real(r8), dimension(ens_size) :: interp_val

      do current_level = 1, model_levels
         call make_location_vertislevel(location, vert_location, real(current_level, r8))
         call interpolate(state_handle, ens_size, vert_location, QTY_GEOPOTENTIAL_HEIGHT, interp_val, istatus)

         if (any(istatus /= 0)) then
            write(string1, *) 'Error in geopotential height interpolation'
            call error_handler(E_ERR, 'get_model_heights', string1, source, revision, revdate)
         end if

         level_heights(:, current_level) = interp_val
      end do
   end subroutine get_model_heights

   ! Sets `loc_out` to the same latitude and longitude as `loc_in`, but at the given vertical level.
   subroutine make_location_vertislevel(loc_in, loc_out, level)
      type(location_type), intent(in) :: loc_in
      type(location_type), intent(out) :: loc_out
      real(r8), intent(in) :: level

      real(r8) :: loc_contents(3)

      loc_contents = get_location(loc_in)
      loc_out = set_location(loc_contents(1), loc_contents(2), level, VERTISLEVEL)
   end subroutine make_location_vertislevel
end module
! END DART PREPROCESS MODULE CODE
