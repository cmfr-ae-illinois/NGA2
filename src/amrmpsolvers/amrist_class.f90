!> AMR integral surface tension class
module amrist_class
    use precision,        only: WP 
    use mathtools,        only: Pi
    use amrvof_class,     only: VFlo,VFhi,vol_eps,BC_LIQ,BC_GAS,BC_REFLECT,BC_USER
    use amrmg_class,      only: amrmg
    use amrmpflow_class,  only: amrmpflow
    use amrmpinc_class,    only: amrmpinc
    use amrdata_class,    only: amrdata
    use amrex_amr_module, only: amrex_box,amrex_boxarray,amrex_distromap,amrex_mfiter
    use string,            only: str_medium
#ifdef USE_IRL
    use amrpic_class,      only: picmfab,pic_container
#endif
    use irl_fortran_interface
    implicit none
    private

    ! Expose Type
    public :: amrist

    !> AMR Integral Surface Tension Calculator Type
    type :: amrist
        ! Name 
        character(len=str_medium) :: name

        ! Flow Solver
        class(amrmpinc), pointer :: fsvf

        ! Options
        real(WP), dimension(3) :: MarangoniOption
        integer :: SurfaceTensionOption,CurvatureOption,SmoothingOption,LevelsetOption
        integer :: NormalOption,MatchingOption,ParaboloidOption
        logical :: TwoD
        real(WP) :: PressureOption 
        real(WP) :: PU_spread

        ! Stresses
        ! Stresses in x direction, then y direction, then z direction. 
        ! Face dependence is indexed on each stress.
        type(amrdata) :: ST_x_stresses,ST_y_stresses,ST_z_stresses
        type(amrdata) :: ST_x_force,ST_y_force,ST_z_force
        type(amrdata) :: CSF_x_force,CSF_y_force,CSF_z_force
        type(amrdata) :: interface_status
        ! Flag to skip registration with amrgrid in case of inheritance
        logical :: skip_registration=.false.
    contains 
        procedure :: temp 
        ! Constructor/destructor
        procedure :: initialize ! Done
        procedure :: finalize ! Done

        ! Lifecycle callbacks
        procedure :: on_init
        procedure :: on_coarse
        procedure :: on_remake
        procedure :: on_clear

        ! Physics 
        procedure :: get_dQdt ! Done
        procedure :: add_surface_tension ! Done 
        ! Visualization

        ! ================== Private 
        ! Momentum Functions

        ! Surface Tension Functions
        procedure, private :: add_integral_surface_tension ! Done
        procedure, private :: add_integral_surface_tension_pressure
        procedure, private :: add_csf_shift_integral_surface_tension_jump 
        procedure, private :: add_paraboloid_surface_tension
        procedure, private :: add_paraboloid_surface_tension_pressure
        ! Integral Surface Tension Methods
        procedure, private :: update_surface_tension_stresses !Done 
        procedure, private :: update_surface_tension_forces ! Done

        ! Pressure Cell Formulation 
        procedure, private :: update_surface_tension_stresses_pressure 
        procedure, private :: update_surface_tension_forces_pressure 
        procedure, private :: apply_surface_tension
        ! Face Paraboloid Formulation 
        procedure, private :: update_surface_tension_stresses_paraboloid
        procedure, private :: update_surface_tension_forces_paraboloid 
        ! Pressure Cell Formulation 
        procedure, private :: update_surface_tension_stresses_pressure_paraboloid 
        procedure, private :: update_surface_tension_forces_pressure_paraboloid 
        procedure, private :: apply_surface_tension_paraboloid 

        ! Ellipsoid Exact Values
        procedure, private :: update_surface_tension_stresses_ellipsoid
        procedure, private :: update_surface_tension_forces_ellipsoid
        ! Shift Formulation
        procedure, private :: update_surface_tension_stresses_shift
        procedure, private :: update_surface_tension_forces_shift
        ! Smoothing Functions
        procedure, private :: apply_laplacian_smoothing
        ! Helpers 
        procedure, private :: add_interface_to_PU_neighborhood ! Done
    end type amrist 
contains
    subroutine temp(this)
        class(amrist), intent(inout) :: this
        print *, "This is a temporary subroutine in the amrist module."
    end subroutine temp

    ! ============================================================================
    ! INITIALIZATION / FINALIZATION
    ! ============================================================================

    subroutine initialize(this,fsvf,name)
        use amrdata_class, only: interp_const
        implicit none 
        class(amrist), target, intent(inout) :: this
        class(amrmpinc), target, intent(in) :: fsvf 
        character(len=*), intent(in), optional :: name
        integer :: lvl
        ! IRL REQUIRED
#ifdef USE_IRL
            ! print *, "Creating IST"
#else
            print *, "ERROR: amrist require IRL usage"
            STOP 
#endif
        if(present(name)) then 
            this%name = trim(name) 
        else 
            this%name ='UNNAMED_IST'
        endif
        ! Store flow solver
        ! Check if 3 or more ghost layers
        this%fsvf=>fsvf
        if(fsvf%nover .lt. 3) then  
            print *, "WARNING: amrinc object has less than 3 ghost layers. 3 required for AMRIST initializiation"
        endif
        ! Initialize AMRData Variables
        ! print *, "INITIALIZING STRESSES"
        call this%ST_x_stresses%initialize(this%fsvf%amr,name='ST_x_Stresses',ncomp=3,ng=this%fsvf%nover)
        call this%ST_y_stresses%initialize(this%fsvf%amr,name='ST_y_Stresses',ncomp=3,ng=this%fsvf%nover)
        call this%ST_z_stresses%initialize(this%fsvf%amr,name='ST_z_Stresses',ncomp=3,ng=this%fsvf%nover)

        call this%ST_x_force%initialize(this%fsvf%amr,name='ST_x_Force',ncomp=1,ng=this%fsvf%nover)
        call this%ST_y_force%initialize(this%fsvf%amr,name='ST_y_Force',ncomp=1,ng=this%fsvf%nover)
        call this%ST_z_force%initialize(this%fsvf%amr,name='ST_z_Force',ncomp=1,ng=this%fsvf%nover)

        call this%CSF_x_force%initialize(this%fsvf%amr,name='CSF_x_Force',ncomp=1,ng=this%fsvf%nover)
        call this%CSF_y_force%initialize(this%fsvf%amr,name='CSF_y_Force',ncomp=1,ng=this%fsvf%nover)
        call this%CSF_z_force%initialize(this%fsvf%amr,name='CSF_z_Force',ncomp=1,ng=this%fsvf%nover)
        ! print *, "ST_x initialized TEST TEST TEST"
        call this%interface_status%initialize(this%fsvf%amr,name='interface_status',ncomp=1,ng=this%fsvf%nover)
        if(.not. this%skip_registration) then 
            select type(this) 
            type is(amrist)
                call this%fsvf%amr%add_on_init   (amrist_on_init,   c_loc(this))
                call this%fsvf%amr%add_on_coarse (amrist_on_coarse, c_loc(this))
                call this%fsvf%amr%add_on_remake (amrist_on_remake, c_loc(this))
                call this%fsvf%amr%add_on_clear  (amrist_on_clear,  c_loc(this))
            end select 
        endif
    end subroutine initialize 

    subroutine finalize(this)
        implicit none
        class(amrist), intent(inout) :: this

        ! Finalize AMRData variables
    end subroutine finalize 

    ! ============================================================================
    ! DISPATCHERS (module-level) - recover concrete amrist type
    ! ============================================================================

    !> Dispatch on_init: calls type-bound method then user callback
    subroutine amrist_on_init(ctx,lvl,time,ba,dm)
        implicit none
        type(c_ptr), intent(in) :: ctx
        integer, intent(in) :: lvl
        real(WP), intent(in) :: time
        type(amrex_boxarray), intent(in) :: ba
        type(amrex_distromap), intent(in) :: dm
        type(amrist), pointer :: this
        call c_f_pointer(ctx,this)
        call this%on_init(lvl,time,ba,dm)
    end subroutine amrist_on_init

    subroutine on_init(this,lvl,time,ba,dm) 
        implicit none
        class(amrist), intent(inout) :: this
        integer, intent(in) :: lvl
        real(WP), intent(in) :: time
        type(amrex_boxarray), intent(in) :: ba
        type(amrex_distromap), intent(in) :: dm

        ! Reset Stresses level layout and zero
        call this%ST_x_stresses%reset_level(lvl,ba,dm); call this%St_x_stresses%setval(val=0.0_WP,lvl=lvl)
        call this%ST_y_stresses%reset_level(lvl,ba,dm); call this%St_y_stresses%setval(val=0.0_WP,lvl=lvl)
        call this%ST_z_stresses%reset_level(lvl,ba,dm); call this%St_z_stresses%setval(val=0.0_WP,lvl=lvl)

        call this%ST_x_force%reset_level(lvl,ba,dm); call this%ST_x_force%setval(val=0.0_WP,lvl=lvl)
        call this%ST_y_force%reset_level(lvl,ba,dm); call this%ST_y_force%setval(val=0.0_WP,lvl=lvl)
        call this%ST_z_force%reset_level(lvl,ba,dm); call this%ST_z_force%setval(val=0.0_WP,lvl=lvl)

        call this%CSF_x_force%reset_level(lvl,ba,dm); call this%CSF_x_force%setval(val=0.0_WP,lvl=lvl)
        call this%CSF_y_force%reset_level(lvl,ba,dm); call this%CSF_y_force%setval(val=0.0_WP,lvl=lvl)
        call this%CSF_z_force%reset_level(lvl,ba,dm); call this%CSF_z_force%setval(val=0.0_WP,lvl=lvl)

        call this%interface_status%reset_level(lvl,ba,dm); call this%interface_status%setval(val=0.0_WP,lvl=lvl)
    end subroutine on_init

    !> Dispatch on_coarse: calls type-bound method
    subroutine amrist_on_coarse(ctx,lvl,time,ba,dm)
        implicit none
        type(c_ptr), intent(in) :: ctx
        integer, intent(in) :: lvl
        real(WP), intent(in) :: time
        type(amrex_boxarray), intent(in) :: ba
        type(amrex_distromap), intent(in) :: dm
        type(amrist), pointer :: this
        call c_f_pointer(ctx,this)
        call this%on_coarse(lvl,time,ba,dm)
    end subroutine amrist_on_coarse

    subroutine on_coarse(this,lvl,time,ba,dm)
        implicit none
        class(amrist), intent(inout) :: this
        integer, intent(in) :: lvl
        real(WP), intent(in) :: time
        type(amrex_boxarray), intent(in) :: ba
        type(amrex_distromap), intent(in) :: dm

        ! Reset Stresses level layout and zero
        call this%ST_x_stresses%reset_level(lvl,ba,dm); call this%St_x_stresses%setval(val=0.0_WP,lvl=lvl)
        call this%ST_y_stresses%reset_level(lvl,ba,dm); call this%St_y_stresses%setval(val=0.0_WP,lvl=lvl)
        call this%ST_z_stresses%reset_level(lvl,ba,dm); call this%St_z_stresses%setval(val=0.0_WP,lvl=lvl)

        call this%ST_x_force%reset_level(lvl,ba,dm); call this%ST_x_force%setval(val=0.0_WP,lvl=lvl)
        call this%ST_y_force%reset_level(lvl,ba,dm); call this%ST_y_force%setval(val=0.0_WP,lvl=lvl)
        call this%ST_z_force%reset_level(lvl,ba,dm); call this%ST_z_force%setval(val=0.0_WP,lvl=lvl)

        call this%CSF_x_force%reset_level(lvl,ba,dm); call this%CSF_x_force%setval(val=0.0_WP,lvl=lvl)
        call this%CSF_y_force%reset_level(lvl,ba,dm); call this%CSF_y_force%setval(val=0.0_WP,lvl=lvl)
        call this%CSF_z_force%reset_level(lvl,ba,dm); call this%CSF_z_force%setval(val=0.0_WP,lvl=lvl)

        call this%interface_status%reset_level(lvl,ba,dm); call this%interface_status%setval(val=0.0_WP,lvl=lvl)
    end subroutine on_coarse
    !> Dispatch on_remake: calls type-bound method
    subroutine amrist_on_remake(ctx,lvl,time,ba,dm)
        implicit none
        type(c_ptr), intent(in) :: ctx
        integer, intent(in) :: lvl
        real(WP), intent(in) :: time
        type(amrex_boxarray), intent(in) :: ba
        type(amrex_distromap), intent(in) :: dm
        type(amrist), pointer :: this
        call c_f_pointer(ctx,this)
        call this%on_remake(lvl,time,ba,dm)
    end subroutine amrist_on_remake

    subroutine on_remake(this,lvl,time,ba,dm)
        implicit none
        class(amrist), intent(inout) :: this
        integer, intent(in) :: lvl
        real(WP), intent(in) :: time
        type(amrex_boxarray), intent(in) :: ba
        type(amrex_distromap), intent(in) :: dm

        ! Reset Stresses level layout and zero
        call this%ST_x_stresses%reset_level(lvl,ba,dm); call this%St_x_stresses%setval(val=0.0_WP,lvl=lvl)
        call this%ST_y_stresses%reset_level(lvl,ba,dm); call this%St_y_stresses%setval(val=0.0_WP,lvl=lvl)
        call this%ST_z_stresses%reset_level(lvl,ba,dm); call this%St_z_stresses%setval(val=0.0_WP,lvl=lvl)

        call this%ST_x_force%reset_level(lvl,ba,dm); call this%ST_x_force%setval(val=0.0_WP,lvl=lvl)
        call this%ST_y_force%reset_level(lvl,ba,dm); call this%ST_y_force%setval(val=0.0_WP,lvl=lvl)
        call this%ST_z_force%reset_level(lvl,ba,dm); call this%ST_z_force%setval(val=0.0_WP,lvl=lvl)

        call this%CSF_x_force%reset_level(lvl,ba,dm); call this%CSF_x_force%setval(val=0.0_WP,lvl=lvl)
        call this%CSF_y_force%reset_level(lvl,ba,dm); call this%CSF_y_force%setval(val=0.0_WP,lvl=lvl)
        call this%CSF_z_force%reset_level(lvl,ba,dm); call this%CSF_z_force%setval(val=0.0_WP,lvl=lvl)

        call this%interface_status%reset_level(lvl,ba,dm); call this%interface_status%setval(val=0.0_WP,lvl=lvl)
    end subroutine on_remake
    !> Dispatch on_clear: calls type-bound method
    subroutine amrist_on_clear(ctx,lvl)
        implicit none
        type(c_ptr), intent(in) :: ctx
        integer, intent(in) :: lvl
        type(amrist), pointer :: this
        call c_f_pointer(ctx,this)
        call this%on_clear(lvl)
    end subroutine amrist_on_clear

    subroutine on_clear(this,lvl)
        implicit none
        class(amrist), intent(inout) :: this
        integer, intent(in) :: lvl

        ! Reset Stresses level layout and zero
        call this%ST_x_stresses%clear_level(lvl)
        call this%ST_y_stresses%clear_level(lvl)
        call this%ST_z_stresses%clear_level(lvl)

        call this%ST_x_force%clear_level(lvl)
        call this%ST_y_force%clear_level(lvl)
        call this%ST_z_force%clear_level(lvl)

        call this%CSF_x_force%clear_level(lvl)
        call this%CSF_y_force%clear_level(lvl)
        call this%CSF_z_force%clear_level(lvl)

        call this%interface_status%clear_level(lvl)

    end subroutine on_clear


    ! ============================================================================
    ! UTILITIES
    ! ============================================================================

    subroutine get_dQdt(this,dQdt,dt,time)
        class(amrist), intent(inout) :: this
        class(amrdata), intent(inout) :: dQdt                        ! Output: momentum RHS (cell-centered)
        real(WP), intent(in) :: dt,time
        call this%fsvf%get_dQdt(dQdt,dt,time)
    end subroutine get_dQdt 

    subroutine add_surface_tension(this,scale)
        class(amrist), intent(inout) :: this
        real(WP), intent(in) :: scale
        ! print *,"START add_surface_tension"
        SELECT CASE (this%SurfaceTensionOption)
            case (2)
                call this%add_integral_surface_tension(scale)
            case (3)
                call this%add_csf_shift_integral_surface_tension_jump(scale)
            case (4)
                call this%add_integral_surface_tension_pressure(scale)
            case(5) 
                call this%add_paraboloid_surface_tension(scale)
            case(6)
                call this%add_paraboloid_surface_tension_pressure(scale)
            CASE DEFAULT
                call this%fsvf%add_surface_tension(scale)
        END SELECT
        ! print *,"END add_surface_tension"
    end subroutine add_surface_tension

    subroutine add_interface_to_PU_neighborhood(this,neighborhood,i,j,k,mfi,solver)
        use f_PUNeigh_RectCub_class
        use f_SeparatorVariant_class
        use f_SeparatorUnion_class
        use amrpic_class, only: is_one_plane,is_full,is_empty,set_to_one_plane,is_paraboloid,get_plane,cut_rectcub_pic 
        use irl_fortran_interface
        class(amrist), intent(inout) :: this
        integer :: i,j,k,lvl
        type(PUNeigh_RectCub_type) :: neighborhood
        type(PUST_RectCub_type), optional :: solver
        real(WP) :: problo(3)
        real(WP) :: dx,dy,dz
        real(WP), dimension(1:3) :: cenInitial,projectedNormal,cen,planeNormal
        real(WP) :: weight_vf, weight_normal, alignment 
        type(amrex_mfiter) :: mfi 
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPLIC
        type(pic_container), dimension(:,:,:,:), contiguous, pointer :: pPIC
        type(pic_container) :: interface_component 
        type(SeparatorVariant_type) :: interface_component_variant
        type(RectCub_type) :: cell
        type(PlanarSep_type) :: planar_sep
        type(Poly_type) :: polygon
        real(WP), dimension(3) :: lo,hi

        ! print *, "START ADD INTERFACE"
        ! Solver Check 
        lvl    = this%fsvf%amr%maxlvl 
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        

        ! print *, "GOT DX"
        call new(cell)
        call new(polygon)
        call new(planar_sep)
        ! print *, "NEWS"
        if(present(solver)) then 
            ! Compute Centroid of cell
            cenInitial = (/this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz/)
            cenInitial = cenInitial + (/dx/2.0_WP,dy/2.0_WP,dz/2.0_WP/)

            ! Get PU Normal
            call getNormalPU(solver,cenInitial(1),cenInitial(2),cenInitial(3),this%PU_spread*this%fsvf%amr%dx(lvl),projectedNormal)
        endif
        ! Get VF and PIC Containers as arrays
        ! print *, " Getting Pointers"
        pVF => this%fsvf%VF%mf(lvl)%dataptr(mfi)
        pPIC => this%fsvf%PIC%dataptr(mfi)
        pPLIC=>this%fsvf%PLIC%dataptr(mfi)

        if(pVF(i,j,k,1) .gt. VFlo .and. pVF(i,j,k,1) .lt. VFhi) then ! Mixed Cell 
            ! First, get plane into 
            ! print *, "ADDING INTERFACE AT",i,j,k
            ! print *, "i,j,k =", i,j,k
            ! print *, "PLIC bounds:"
            ! print *, lbound(pPLIC,1), ubound(pPLIC,1)
            ! print *, lbound(pPLIC,2), ubound(pPLIC,2)
            ! print *, lbound(pPLIC,3), ubound(pPLIC,3)
            ! print *, lbound(pPLIC,4), ubound(pPLIC,4)
            if (is_full(pPLIC(i,j,k,:)).or.is_empty(pPLIC(i,j,k,:))) then 
                print *,"NO VALID PLANE"
                return 
            endif

            interface_component = pPIC(i,j,k,1)
            call new(interface_component_variant,interface_component)

            call setNumberOfPlanes(planar_sep,1)
            call setPlane(planar_sep,0,pPLIC(i,j,k,1:3),pPLIC(i,j,k,4))
            lo=[this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz]
            hi=[this%fsvf%amr%xlo+real(i+1,WP)*dx,this%fsvf%amr%ylo+real(j+1,WP)*dy,this%fsvf%amr%zlo+real(k+1,WP)*dz]
            call construct_2pt(cell,lo,hi)
            call getPoly(cell,planar_sep,0,polygon)
            ! cen = calculateCentroid(polygon)
            cen = (/this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz/)
            cen = cen + (/dx/2.0_WP,dy/2.0_WP,dz/2.0_WP/)
        
            if (getNumberOfVertices(polygon).lt.3) then
                ! print *,"WARNING: DEGENERATE POLYGON IN PU NEIGHBORHOOD" 
                ! print *, "i,j,k =", i,j,k
                ! print *, "xlo,ylo,zlo =", this%fsvf%amr%xlo, &
                !                         this%fsvf%amr%ylo, &
                !                         this%fsvf%amr%zlo
                ! print *, "dx,dy,dz =", dx,dy,dz
                ! print *, "lvl =", lvl
                ! print *, cen
            endif

            ! Compute VF Weight
            weight_vf = 1.0_WP 
            if(pVF(i,j,k,1) .lt. 0.1) then 
                weight_vf = 0.5_WP - 0.5_WP * COS(10.0_WP*Pi*pVF(i,j,k,1))
            endif 

            if(pVF(i,j,k,1) .gt. 0.9) then 
                weight_vf = 0.5_WP - 0.5_WP * COS(10.0_WP*Pi*(1.0_WP-pVF(i,j,k,1)))
            endif 

            ! Compute Normal Weight
            weight_normal = 1.0_WP
            if(present(solver)) then 
                if (getNumberOfVertices(polygon).lt.3) then
                    ! print *,"WARNING: DEGENERATE POLYGON IN PU NEIGHBORHOOD"
                endif
                alignment = sum(projectedNormal*planeNormal)
                weight_normal = max(alignment,0.0_WP)
            endif

            ! Add Member 
            call addMember(neighborhood,cen,weight_vf*weight_normal,interface_component_variant,0.0_WP)
        endif
    end subroutine add_interface_to_PU_neighborhood 

    ! ============================================================================
    ! PHYSICS METHODS
    ! ============================================================================

    subroutine add_integral_surface_tension(this,scale)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_face
        implicit none
        class(amrist), intent(inout) :: this
        real(WP), intent(in) :: scale 

        type(amrex_multifab),dimension(:), allocatable :: STFx,STFy,STFz
        type(amrex_mfiter) :: mfi 
        type(amrex_box) :: bx
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP) :: dxi,dyi,dzi,VF_f,mysurf,mycurv
        integer :: lvl,i,j,k
        
        ! print *, "START add_integral_surface_tension"
        ! Guard: no surface tension or clvl<maxlvl
        if (this%fsvf%sigma.eq.0.0_WP.or.this%fsvf%amr%clvl().lt.this%fsvf%amr%maxlvl) return
        ! Build temp face flux mfabs
        allocate(STFx(0:this%fsvf%amr%clvl()),STFy(0:this%fsvf%amr%clvl()),STFz(0:this%fsvf%amr%clvl()))
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_build(lvl,STFx(lvl),ncomp=1,nover=1,atface=[.true., .false.,.false.]); call STFx(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFy(lvl),ncomp=1,nover=1,atface=[.false.,.true., .false.]); call STFy(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFz(lvl),ncomp=1,nover=1,atface=[.false.,.false.,.true. ]); call STFz(lvl)%setval(0.0_WP)
        end do

        ! Here we make the forces
        call this%update_surface_tension_forces(STFx,STFy,STFz)
        
        ! Smoothing
        ! select case (this%SmoothingOption)
        !     case (1)
        !         ! No smoothing
        !     case (2)
        !         ! print *, "Laplacian Smoothing"
        !         call this%apply_laplacian_smoothing(STFx,STFy,STFz)
        !     case default
        !         ! No smoothing
        ! end select

        ! Average down face fluxes from finest to coarser levels
        do lvl=this%fsvf%amr%clvl()-1,0,-1
            call amrmfab_average_down_face(fmf=STFx(lvl+1),cmf=STFx(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_face(fmf=STFy(lvl+1),cmf=STFy(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_face(fmf=STFz(lvl+1),cmf=STFz(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
        end do
        ! Apply fluxes
        call this%fsvf%apply_face_fluxes(scale,STFx,STFy,STFz)
        ! Destroy temps
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_destroy(STFx(lvl))
            call this%fsvf%amr%mfab_destroy(STFy(lvl))
            call this%fsvf%amr%mfab_destroy(STFz(lvl))
        end do
        deallocate(STFx,STFy,STFz)
        ! print *, "END add_integral_surface_tension"
    end subroutine add_integral_surface_tension

    subroutine add_paraboloid_surface_tension(this,scale)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_face
        implicit none
        class(amrist), intent(inout) :: this
        real(WP), intent(in) :: scale 

        type(amrex_multifab),dimension(:), allocatable :: STFx,STFy,STFz
        type(amrex_mfiter) :: mfi 
        type(amrex_box) :: bx
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP) :: dxi,dyi,dzi,VF_f,mysurf,mycurv
        integer :: lvl,i,j,k
        
        ! print *, "START add_integral_surface_tension"
        ! Guard: no surface tension or clvl<maxlvl
        if (this%fsvf%sigma.eq.0.0_WP.or.this%fsvf%amr%clvl().lt.this%fsvf%amr%maxlvl) return
        ! Build temp face flux mfabs
        allocate(STFx(0:this%fsvf%amr%clvl()),STFy(0:this%fsvf%amr%clvl()),STFz(0:this%fsvf%amr%clvl()))
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_build(lvl,STFx(lvl),ncomp=1,nover=1,atface=[.true., .false.,.false.]); call STFx(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFy(lvl),ncomp=1,nover=1,atface=[.false.,.true., .false.]); call STFy(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFz(lvl),ncomp=1,nover=1,atface=[.false.,.false.,.true. ]); call STFz(lvl)%setval(0.0_WP)
        end do

        ! Here we make the forces
        call this%update_surface_tension_forces_paraboloid(STFx,STFy,STFz)
        
        ! Smoothing
        ! select case (this%SmoothingOption)
        !     case (1)
        !         ! No smoothing
        !     case (2)
        !         ! print *, "Laplacian Smoothing"
        !         call this%apply_laplacian_smoothing(STFx,STFy,STFz)
        !     case default
        !         ! No smoothing
        ! end select

        ! Average down face fluxes from finest to coarser levels
        do lvl=this%fsvf%amr%clvl()-1,0,-1
            call amrmfab_average_down_face(fmf=STFx(lvl+1),cmf=STFx(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_face(fmf=STFy(lvl+1),cmf=STFy(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_face(fmf=STFz(lvl+1),cmf=STFz(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
        end do
        ! Apply fluxes
        call this%fsvf%apply_face_fluxes(scale,STFx,STFy,STFz)
        ! Destroy temps
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_destroy(STFx(lvl))
            call this%fsvf%amr%mfab_destroy(STFy(lvl))
            call this%fsvf%amr%mfab_destroy(STFz(lvl))
        end do
        deallocate(STFx,STFy,STFz)
        ! print *, "END add_integral_surface_tension"
    end subroutine add_paraboloid_surface_tension

    subroutine add_integral_surface_tension_pressure(this,scale)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_cell
        implicit none
        class(amrist), intent(inout) :: this
        real(WP), intent(in) :: scale 

        type(amrex_multifab),dimension(:), allocatable :: STFx,STFy,STFz
        type(amrex_mfiter) :: mfi 
        type(amrex_box) :: bx
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP) :: dxi,dyi,dzi,VF_f,mysurf,mycurv
        integer :: lvl,i,j,k
        
        ! print *, "START add_integral_surface_tension"
        ! Guard: no surface tension or clvl<maxlvl
        if (this%fsvf%sigma.eq.0.0_WP.or.this%fsvf%amr%clvl().lt.this%fsvf%amr%maxlvl) return
        ! Build temp face flux mfabs
        allocate(STFx(0:this%fsvf%amr%clvl()),STFy(0:this%fsvf%amr%clvl()),STFz(0:this%fsvf%amr%clvl()))
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_build(lvl,STFx(lvl),ncomp=1,nover=1); call STFx(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFy(lvl),ncomp=1,nover=1); call STFy(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFz(lvl),ncomp=1,nover=1); call STFz(lvl)%setval(0.0_WP)
        end do

        ! Here we make the forces
        ! print *, "Before Force Update"
        call this%update_surface_tension_forces_pressure(STFx,STFy,STFz)
        ! print *, "After Force Update"
        ! Apply Smoothing
        ! print *, "Smoothing Option Inside: ",this%SmoothingOption
        ! select case (this%SmoothingOption)
        !     case (1)
        !         ! No smoothing
        !     case (2)
        !         ! print *, "Laplacian Smoothing"
        !         call this%apply_laplacian_smoothing(STFx,STFy,STFz)
        !     case default
        !         ! No smoothing
        ! end select

        ! Average down face fluxes from finest to coarser levels
        ! print *,"Average Down"
        do lvl=this%fsvf%amr%clvl()-1,0,-1
            call amrmfab_average_down_cell(fmf=STFx(lvl+1),cmf=STFx(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_cell(fmf=STFy(lvl+1),cmf=STFy(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_cell(fmf=STFz(lvl+1),cmf=STFz(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
        end do
        ! Apply fluxes
        ! print *, "Apply_Surface_Tension"
        call this%apply_surface_tension(scale,STFx,STFy,STFz)
        ! Destroy temps
        ! print *, "Destroy"
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_destroy(STFx(lvl))
            call this%fsvf%amr%mfab_destroy(STFy(lvl))
            call this%fsvf%amr%mfab_destroy(STFz(lvl))
        end do
        ! print *, "Deallocate"
        deallocate(STFx,STFy,STFz)
        ! print *, "END add_integral_surface_tension"
    end subroutine add_integral_surface_tension_pressure

    subroutine add_paraboloid_surface_tension_pressure(this,scale)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_cell
        implicit none
        class(amrist), intent(inout) :: this
        real(WP), intent(in) :: scale 

        type(amrex_multifab),dimension(:), allocatable :: STFx,STFy,STFz
        type(amrex_mfiter) :: mfi 
        type(amrex_box) :: bx
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP) :: dxi,dyi,dzi,VF_f,mysurf,mycurv
        integer :: lvl,i,j,k
        
        ! print *, "START add_integral_surface_tension"
        ! Guard: no surface tension or clvl<maxlvl
        if (this%fsvf%sigma.eq.0.0_WP.or.this%fsvf%amr%clvl().lt.this%fsvf%amr%maxlvl) return
        ! Build temp face flux mfabs
        allocate(STFx(0:this%fsvf%amr%clvl()),STFy(0:this%fsvf%amr%clvl()),STFz(0:this%fsvf%amr%clvl()))
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_build(lvl,STFx(lvl),ncomp=1,nover=1); call STFx(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFy(lvl),ncomp=1,nover=1); call STFy(lvl)%setval(0.0_WP)
            call this%fsvf%amr%mfab_build(lvl,STFz(lvl),ncomp=1,nover=1); call STFz(lvl)%setval(0.0_WP)
        end do

        ! Here we make the forces
        ! print *, "Before Force Update"
        call this%update_surface_tension_forces_pressure_paraboloid(STFx,STFy,STFz)
        ! print *, "After Force Update"
        ! Apply Smoothing
        ! print *, "Smoothing Option Inside: ",this%SmoothingOption
        ! select case (this%SmoothingOption)
        !     case (1)
        !         ! No smoothing
        !     case (2)
        !         ! print *, "Laplacian Smoothing"
        !         call this%apply_laplacian_smoothing(STFx,STFy,STFz)
        !     case default
        !         ! No smoothing
        ! end select

        ! Average down face fluxes from finest to coarser levels
        ! print *,"Average Down"
        do lvl=this%fsvf%amr%clvl()-1,0,-1
            call amrmfab_average_down_cell(fmf=STFx(lvl+1),cmf=STFx(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_cell(fmf=STFy(lvl+1),cmf=STFy(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
            call amrmfab_average_down_cell(fmf=STFz(lvl+1),cmf=STFz(lvl),rr=[this%fsvf%amr%rrefx(lvl),this%fsvf%amr%rrefy(lvl),this%fsvf%amr%rrefz(lvl)],cgeom=this%fsvf%amr%geom(lvl))
        end do
        ! Apply fluxes
        ! print *, "Apply_Surface_Tension"
        call this%apply_surface_tension(scale,STFx,STFy,STFz)
        ! Destroy temps
        ! print *, "Destroy"
        do lvl=0,this%fsvf%amr%clvl()
            call this%fsvf%amr%mfab_destroy(STFx(lvl))
            call this%fsvf%amr%mfab_destroy(STFy(lvl))
            call this%fsvf%amr%mfab_destroy(STFz(lvl))
        end do
        ! print *, "Deallocate"
        deallocate(STFx,STFy,STFz)
        ! print *, "END add_integral_surface_tension"
    end subroutine add_paraboloid_surface_tension_pressure

   !> Apply pre-built cell-centered fluxes to Q
   !> and reconstruct face velocities from the updated Q
   subroutine apply_surface_tension(this,scale,Fx,Fy,Fz)
    use amrex_amr_module, only: amrex_multifab
    implicit none

    class(amrist), intent(inout) :: this
    real(WP), intent(in) :: scale
    type(amrex_multifab), intent(in) :: Fx(0:),Fy(0:),Fz(0:)

    type(amrex_box) :: bx
    type(amrex_mfiter) :: mfi
    integer :: lvl,i,j,k

    real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pFx,pFy,pFz

    ! do lvl=0,this%fsvf%amr%clvl()
    !     ! Cell-centered velocity
    !     call this%fsvf%Q%mf(lvl)%saxpy(scale,Fx(lvl),1,1,1,0)
    !     call this%fsvf%Q%mf(lvl)%saxpy(scale,Fy(lvl),1,2,1,0)
    !     call this%fsvf%Q%mf(lvl)%saxpy(scale,Fz(lvl),1,3,1,0)
    ! end do

    ! Traverse levels
    do lvl=0,this%fsvf%amr%clvl()

        ! Loop over tiles
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())

            ! Get pointers to data
            pQ =>this%fsvf%Q%mf(lvl)%dataptr(mfi)
            pFx=>Fx(lvl)%dataptr(mfi)
            pFy=>Fy(lvl)%dataptr(mfi)
            pFz=>Fz(lvl)%dataptr(mfi)

            ! Get cell-centered tile box
            bx=mfi%tilebox()

            ! Update cell-centered velocity
            do k=bx%lo(3),bx%hi(3)
                do j=bx%lo(2),bx%hi(2)
                    do i=bx%lo(1),bx%hi(1)

                    pQ(i,j,k,1)=pQ(i,j,k,1)+scale*pFx(i,j,k,1)
                    pQ(i,j,k,2)=pQ(i,j,k,2)+scale*pFy(i,j,k,1)
                    pQ(i,j,k,3)=pQ(i,j,k,3)+scale*pFz(i,j,k,1)

                    end do
                end do
            end do

        end do
        call this%fsvf%amr%mfiter_destroy(mfi)

    end do

    ! Synchronize Q ghost cells
    do lvl=0,this%fsvf%amr%clvl()
        call this%fsvf%Q%mf(lvl)%fill_boundary( &
            this%fsvf%amr%geom(lvl))
    end do
    
    ! Reconstruct face-centered velocities from Q
    call this%fsvf%get_face_velocity()
    ! Update Boundaries
   end subroutine apply_surface_tension

    subroutine add_csf_shift_integral_surface_tension_jump(this,scale)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_face
        implicit none 
        class(amrist), intent(inout) :: this
        type(amrex_multifab),dimension(:), allocatable :: STFx,STFy,STFz
        real(WP) :: scale
        print *, "This is the add_csf_shift_integral_surface_tension_jump subroutine in the amrist module."
    end subroutine add_csf_shift_integral_surface_tension_jump 

    subroutine update_surface_tension_stresses(this)
        use irl_fortran_interface
        use f_PUNeigh_RectCub_class
        class(amrist), intent(inout) :: this
        type(PUST_RectCub_type) :: solver
        real(WP) :: dx,dy,dz
        integer :: lvl,i,j,k 
        integer :: i_in,j_in, k_in 
        integer :: shift_first_index,shift_second_index
        real(WP), dimension(1:3) :: dvec,shift
        real(WP), dimension(1:3) :: pressure_cell_center,velocity_cell_center,face_center 
        real(WP), dimension(1:3) :: force
        real(WP), dimension(1:3) :: P0,P1,P2,P3 
        type(PUNeigh_RectCub_type) :: neighborhood,neighborhood_trimmed
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z

        ! print *, "START update_surface_tension_stresses"
        lvl = this%fsvf%amr%maxlvl 
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        dvec = (/dx,dy,dz/)
        ! Create Neighborhood and Solver
        call new(neighborhood) 
        call new(neighborhood_trimmed) 
        call new(solver)

        ! Iterate Over Domain at Finest lvl 
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            ! print *,"GETTING POINTERS"
            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)
            bx = mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)

                ! Here we make the Neighborhood 
                ! print *,"Neighborhood1"
                call emptyNeighborhood(neighborhood)
                do i_in = -3,3; do j_in = -3,3; do k_in = -3,3 
                    call this%add_interface_to_PU_neighborhood(neighborhood,i+i_in, j+j_in, k+k_in,mfi)
                end do; end do; end do;
                ! print *,"DONE NEIGHBORHOOD"
                call setNeighborhood(solver,neighborhood)
                call setKernelSize(solver, this%PU_spread*dx) 

                ! Remake Neighborhood with normal weights
                ! call emptyNeighborhood(neighborhood)
                ! do i_in = -3,3; do j_in = -3,3; do k_in = -3,3 
                !     call this%add_interface_to_PU_neighborhood(neighborhood,i+i_in, j+j_in, k+k_in,mfi,solver)
                ! end do; end do; end do;
                ! call setNeighborhood(solver,neighborhood)
                ! call setKernelSize(solver, this%PU_spread*dx) 

                ! Get Stresses 
                pressure_cell_center = (/this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz/)
                pressure_cell_center = pressure_cell_center + dvec/2
                do i_in = 1,3 
                    ! Set up shift to velocity cell
                    shift = (/0.0_WP,0.0_WP,0.0_WP/)  
                    shift(i_in) = dvec(i_in)/2
                    ! Move center to velocity cell we are looking at
                    velocity_cell_center = pressure_cell_center - shift
                    do j_in = 1,3 
                        force = (/0.0_WP,0.0_WP,0.0_WP/)
                        ! Shift from velocity cell center ot the face center we are looking at:
                        shift = (/0.0_WP,0.0_WP,0.0_WP/)  
                        shift(j_in) = dvec(j_in)/2
                        face_center = velocity_cell_center + shift
                        ! Now that we have the face center and normal direction (all positive normals)
                        ! we can use the pattern below to get a CCW orientation:
                        ! -- =>  +- => ++ => -+
                        ! The directions we apply this two are the directions perpendicular to our normal, in CCW order. This is to say if our directional order is:
                        ! (x,y,z) then we use  (y,z) for x normal, (z,x) for y normal, and (x,y) for z normal
                        ! This is where we define those directions, in indices
                        shift_first_index = mod(j_in,3)+1
                        shift_second_index = mod(j_in+1,3)+1
                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = -shift(shift_first_index)
                        shift(shift_second_index) = -shift(shift_second_index)
                        P0 = face_center + shift

                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = shift(shift_first_index)
                        shift(shift_second_index) = -shift(shift_second_index)
                        P1 = face_center + shift

                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = shift(shift_first_index)
                        shift(shift_second_index) = shift(shift_second_index)
                        P2 = face_center + shift

                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = -shift(shift_first_index)
                        shift(shift_second_index) = shift(shift_second_index)
                        P3 = face_center + shift

                        ! Now that we have the face corners, run the code and get the force
                        ! if(this%fsvf%VF(i,j,k) .gt. 1e-12 .and. this%fsvf%VF(i,j,k) .lt. 1.0_WP - 1e-12) then 
                        ! print *, "Marangoni Option:",this%MarangoniOption
                        
                        call solveFace(solver,this%fsvf%sigma,P0,P1,P2,P3,this%PU_spread*dx,this%PressureOption,this%MarangoniOption,force)
                        
                        ! Now that we have the force, store it properly 
                        if(i_in .eq. 1) then 
                            pSigma_x(i,j,k,j_in) = force(i_in) 
                        elseif(i_in .eq. 2) then 
                            pSigma_y(i,j,k,j_in) = force(i_in) 
                        elseif (i_in .eq. 3) then 
                            pSigma_z(i,j,k,j_in) = force(i_in) 
                        endif 

                        ! print *, "==================================="
                        ! print *, "i_in,j_in: ",i_in,j_in
                        ! print *, "pressure_cell_center: ", pressure_cell_center
                        ! print *, "velocity_cell_center: ", velocity_cell_center
                        ! print *, "face_center: ", face_center 
                        ! print *, "shift_first_index: ", shift_first_index 
                        ! print *, "shift_second_index: ", shift_second_index 
                        ! print *, "P0: ", P0
                        ! print *, "P1: ", P1
                        ! print *, "P2: ", P2
                        ! print *, "P3: ", P3
                        ! write(*,'(A)', advance='no') "For Desmos: [("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='no') P0(shift_first_index), ",", P0(shift_second_index), "),("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='no') P1(shift_first_index), ",", P1(shift_second_index), "),("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='no') P2(shift_first_index), ",", P2(shift_second_index), "),("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='yes') P3(shift_first_index), ",", P3(shift_second_index), ")]"
                        ! print *, "==================================="
                    enddo
                enddo
                ! print *, "OUT STRESS LOOP"
            end do; end do; end do
            ! print *,"OUT BOX LOOP"
        enddo 
        call this%ST_x_stresses%sync_lvl(lvl)
        call this%ST_y_stresses%sync_lvl(lvl)
        call this%ST_z_stresses%sync_lvl(lvl)
        ! print *, "OUT MFI LOOP"
    end subroutine update_surface_tension_stresses 
    

    subroutine update_surface_tension_forces(this,STFx,STFy,STFz)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_face
        implicit none 
        class(amrist), intent(inout) :: this
        type(amrex_multifab),dimension(:), allocatable, intent(inout) :: STFx,STFy,STFz
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        integer :: lvl,i,j,k
        real(WP) :: dxi,dyi,dzi,x,y,z,dx,dy,dz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx,pSTFy,pSTFz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz,pSTFy_viz,pSTFz_viz

        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz_CSF,pSTFy_viz_CSF,pSTFz_viz_CSF
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pSubVF,pCurv,pSD
        real(WP) :: VF_f,mysurf,mycurv
        ! print *, "START update_surface_tension_forces"
        call this%update_surface_tension_stresses()
        ! Here we are going to compute the CSF Force for comparision
        lvl = this%fsvf%amr%maxlvl 
        dxi=1.0_WP/this%fsvf%amr%dx(lvl); dyi=1.0_WP/this%fsvf%amr%dy(lvl); dzi=1.0_WP/this%fsvf%amr%dz(lvl)
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        ! print *, "DXI = ", dxi,dyi,dzi
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            pSTFx =>STFx(lvl)%dataptr(mfi)
            pSTFy =>STFy(lvl)%dataptr(mfi)
            pSTFz =>STFz(lvl)%dataptr(mfi)

            pSTFx_viz =>this%ST_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz =>this%ST_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz =>this%ST_z_force%mf(lvl)%dataptr(mfi)

            pSTFx_viz_CSF =>this%CSF_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz_CSF =>this%CSF_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz_CSF =>this%CSF_z_force%mf(lvl)%dataptr(mfi)

            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)

            pVF   =>this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pSubVF=>this%fsvf%subVF%dataptr(mfi)
            pCurv =>this%fsvf%curv%dataptr(mfi)
            pSD   =>this%fsvf%SD%dataptr(mfi)
            ! stresses are stored at cell centers
            ! X Faces
            bx=mfi%nodaltilebox(1) 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSTFx(i,j,k,1)= (pSigma_x(i,j,k,1)-pSigma_x(i-1,j,k,1)) * dxi*dyi*dzi+ &
                                (pSigma_x(i,j,k,2)-pSigma_x(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFx(i,j,k,1) = pSTFx(i,j,k,1) + &
                                (pSigma_x(i,j,k,3)-pSigma_x(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=0.5_WP*(pSubVF(i-1,j,k,2)+pSubVF(i,j,k,1))
                pSTFx(i,j,k,1) = pSTFx(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFx_viz(i,j,k,1) = pSTFx(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i-1:i,j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i-1:i,j,k,1)*pCurv(i-1:i,j,k,1))/mysurf
                pSTFx_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i-1,j,k,1))*dxi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))

            end do; end do; end do

            ! Y Faces
            bx=mfi%nodaltilebox(2) 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSTFy(i,j,k,1)= (pSigma_y(i,j,k,1)-pSigma_y(i-1,j,k,1)) * dxi*dyi*dzi + &
                                (pSigma_y(i,j,k,2)-pSigma_y(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFy(i,j,k,1) = pSTFy(i,j,k,1) + &
                                (pSigma_y(i,j,k,3)-pSigma_y(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=0.5_WP*(pSubVF(i,j-1,k,4)+pSubVF(i,j,k,3))
                pSTFy(i,j,k,1) = pSTFy(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFy_viz(i,j,k,1) = pSTFy(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i,j-1:j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j-1:j,k,1)*pCurv(i,j-1:j,k,1))/mysurf
                pSTFy_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j-1,k,1))*dyi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
            end do; end do; end do

            ! Z Faces
            bx=mfi%nodaltilebox(3) 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSTFz(i,j,k,1)= 0.0_WP
                if(.not. this%TwoD) then 
                    pSTFz(i,j,k,1)= (pSigma_z(i,j,k,1)-pSigma_z(i-1,j,k,1)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,2)-pSigma_z(i,j-1,k,2)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,3)-pSigma_z(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=0.5_WP*(pSubVF(i,j,k-1,6)+pSubVF(i,j,k,5))
                pSTFz(i,j,k,1) = pSTFz(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFz_viz(i,j,k,1) = pSTFz(i,j,k,1)

                mycurv=0.0_WP
                mysurf=sum(pSD(i,j,k-1:k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j,k-1:k,1)*pCurv(i,j,k-1:k,1))/mysurf
                pSTFz_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j,k-1,1))*dzi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
            end do; end do; end do
        enddo 

        ! Fill same-level ghost cells, including periodic boundaries
        call STFx(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFy(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFz(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))

        call this%fsvf%amr%mfiter_destroy(mfi)  
        ! print *, "END update_surface_tension_forces"       
    end subroutine update_surface_tension_forces

     subroutine update_surface_tension_stresses_pressure(this)
        use irl_fortran_interface
        use f_PUNeigh_RectCub_class
        class(amrist), intent(inout) :: this
        type(PUST_RectCub_type) :: solver
        real(WP) :: dx,dy,dz
        real(WP) :: adjacentVF
        integer :: lvl,i,j,k,count
        integer :: i_in,j_in, k_in 
        integer :: shift_first_index,shift_second_index
        real(WP), dimension(1:3) :: dvec,shift,face_normal
        real(WP), dimension(1:3) :: pressure_cell_center,velocity_cell_center,face_center 
        real(WP), dimension(1:3) :: force,force2
        real(WP), dimension(1:3) :: P0,P1,P2,P3 
        type(PUNeigh_RectCub_type) :: neighborhood,neighborhood_trimmed
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        integer, dimension(1:3) :: shift_index_normal
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPLIC
        type(pic_container), dimension(:,:,:,:), contiguous, pointer :: pPIC
        type(pic_container) :: interface_component,adjacent_interface_component
        type(SeparatorVariant_type) :: interface_component_variant,adjacent_interface_component_variant

        ! print *, "START update_surface_tension_stresses"
        lvl = this%fsvf%amr%maxlvl 
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        dvec = (/dx,dy,dz/)
        ! Create Neighborhood and Solver
        call new(neighborhood) 
        call new(neighborhood_trimmed) 
        call new(solver)

        ! Iterate Over Domain at Finest lvl 
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            ! print *,"GETTING POINTERS"
            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)

            pVF => this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pPIC => this%fsvf%PIC%dataptr(mfi)
            pPLIC=>this%fsvf%PLIC%dataptr(mfi)

            bx = mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)

                ! Here we make the Neighborhood 
                ! print *,"Neighborhood1"
                call emptyNeighborhood(neighborhood)
                do i_in = -3,3; do j_in = -3,3; do k_in = -3,3 
                    call this%add_interface_to_PU_neighborhood(neighborhood,i+i_in, j+j_in, k+k_in,mfi)
                end do; end do; end do;
                ! print *,"DONE NEIGHBORHOOD"
                call setNeighborhood(solver,neighborhood)
                call setKernelSize(solver, this%PU_spread*dx) 

                ! Remake Neighborhood with normal weights
                ! call emptyNeighborhood(neighborhood)
                ! do i_in = -3,3; do j_in = -3,3; do k_in = -3,3 
                !     call this%add_interface_to_PU_neighborhood(neighborhood,i+i_in, j+j_in, k+k_in,mfi,solver)
                ! end do; end do; end do;
                ! call setNeighborhood(solver,neighborhood)
                ! call setKernelSize(solver, this%PU_spread*dx) 

                ! Get Stresses 
                pressure_cell_center = (/this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz/)
                pressure_cell_center = pressure_cell_center + dvec/2
                do j_in = 1,3  ! J Corresponds to the normal of the face - 1=X,2=Y,3=Z
                    force = (/0.0_WP,0.0_WP,0.0_WP/)
                    ! Shift from velocity cell center ot the face center we are looking at:
                    shift = (/0.0_WP,0.0_WP,0.0_WP/) 
                    shift_index_normal = (/0,0,0/)
                    shift_index_normal(j_in) = 1
                    face_normal = (/0.0_WP,0.0_WP,0.0_WP/)
                    face_normal(j_in) = 1.0_WP
                    shift(j_in) = dvec(j_in)/2
                    face_center = pressure_cell_center + shift
                    ! Now that we have the face center and normal direction (all positive normals)
                    ! we can use the pattern below to get a CCW orientation:
                    ! -- =>  +- => ++ => -+
                    ! The directions we apply this two are the directions perpendicular to our normal, in CCW order. This is to say if our directional order is:
                    ! (x,y,z) then we use  (y,z) for x normal, (z,x) for y normal, and (x,y) for z normal
                    ! This is where we define those directions, in indices
                    shift_first_index = mod(j_in,3)+1
                    shift_second_index = mod(j_in+1,3)+1
                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = -shift(shift_first_index)
                    shift(shift_second_index) = -shift(shift_second_index)
                    P0 = face_center + shift

                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = shift(shift_first_index)
                    shift(shift_second_index) = -shift(shift_second_index)
                    P1 = face_center + shift

                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = shift(shift_first_index)
                    shift(shift_second_index) = shift(shift_second_index)
                    P2 = face_center + shift

                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = -shift(shift_first_index)
                    shift(shift_second_index) = shift(shift_second_index)
                    P3 = face_center + shift
                    
                    ! This computes it in the originalk face, using the original method
                    SELECT CASE (this%LevelsetOption)
                        case (2)
                            ! In the paraboloid representation of the interface, we need to do the current cell and the adjacent cell passing in. 
                            ! First do current cell, as always
                            adjacentVF = pVF(i,j,k,1)
                            force = (/0.0_WP,0.0_WP,0.0_WP/)
                            count = 0.0_WP
                            if(adjacentVF .gt. 1e-9 .and. adjacentVF .lt. 1.0_WP - 1e-9) then 
                                interface_component = pPIC(i,j,k,1)
                                call new(interface_component_variant,interface_component)
                                call solveFaceParaboloid(solver,this%fsvf%sigma,P0,P1,P2,P3,interface_component_variant,this%PressureOption,this%MarangoniOption,force)
                                ! Make sure that force is in the same direction as face normal
                                if(sum(force*face_normal) .lt. -1e-12) then
                                    force = -force
                                endif
                                count = count + 1.0_WP
                            endif

                            ! If adjacent cell in the face normal direction is nonempty, do it there too
                            adjacentVF = pVF(i+shift_index_normal(1),j+shift_index_normal(2),k+shift_index_normal(3),1)
                            force2 = (/0.0_WP,0.0_WP,0.0_WP/)
                            if(adjacentVF .gt. 1e-9 .and. adjacentVF .lt. 1.0_WP - 1e-9) then 
                                adjacent_interface_component = pPIC(i+shift_index_normal(1),j+shift_index_normal(2),k+shift_index_normal(3),1)
                                call new(adjacent_interface_component_variant,adjacent_interface_component)
                                call solveFaceParaboloid(solver,this%fsvf%sigma,P0,P1,P2,P3,adjacent_interface_component_variant,this%PressureOption,this%MarangoniOption,force2)
                                ! Make sure that force is in the same direction as face normal
                                if(sum(force2*face_normal) .lt. -1e-12) then
                                    force2 = -force2
                                endif
                                ! Now average two forces for the face
                                count = count + 1.0_WP
                            endif
                            if(count .gt. 1e-12) then 
                                force = (force+force2)/count
                            else 
                                force = (/0.0_WP,0.0_WP,0.0_WP/)
                            endif
                            
                        CASE DEFAULT
                            call solveFace(solver,this%fsvf%sigma,P0,P1,P2,P3,this%PU_spread*dx,this%PressureOption,this%MarangoniOption,force)
                    END SELECT
                        
                    ! if(sqrt(sum(force**2)).gt. 1) then 
                    !     print *, "FORCE = ", force 
                    ! endif
                    ! Now that we have the force, store it properly 
                    pSigma_x(i,j,k,j_in) = force(1)
                    pSigma_y(i,j,k,j_in) = force(2)
                    pSigma_z(i,j,k,j_in) = force(3)
                enddo
                ! print *, "OUT STRESS LOOP"
            end do; end do; end do
            ! print *,"OUT BOX LOOP"
        enddo 
        call this%ST_x_stresses%sync_lvl(lvl)
        call this%ST_y_stresses%sync_lvl(lvl)
        call this%ST_z_stresses%sync_lvl(lvl)
        ! print *, "OUT MFI LOOP"
    end subroutine update_surface_tension_stresses_pressure
    

    subroutine update_surface_tension_forces_pressure(this,STFx,STFy,STFz)
        use amrex_amr_module, only: amrex_multifab
        implicit none 
        class(amrist), intent(inout) :: this
        type(amrex_multifab),dimension(:), allocatable, intent(inout) :: STFx,STFy,STFz
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        integer :: lvl,i,j,k
        real(WP) :: dxi,dyi,dzi,x,y,z,dx,dy,dz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx,pSTFy,pSTFz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz,pSTFy_viz,pSTFz_viz

        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz_CSF,pSTFy_viz_CSF,pSTFz_viz_CSF
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pSubVF,pCurv,pSD
        real(WP) :: VF_f,mysurf,mycurv
        ! print *, "START update_surface_tension_forces"
        ! print *, "Before Stress Update"
        call this%update_surface_tension_stresses_pressure()
        ! print *, "After Stress Update"
        ! Here we are going to compute the CSF Force for comparision
        lvl = this%fsvf%amr%maxlvl 
        dxi=1.0_WP/this%fsvf%amr%dx(lvl); dyi=1.0_WP/this%fsvf%amr%dy(lvl); dzi=1.0_WP/this%fsvf%amr%dz(lvl)
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        ! print *, "DXI = ", dxi,dyi,dzi
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            pSTFx =>STFx(lvl)%dataptr(mfi)
            pSTFy =>STFy(lvl)%dataptr(mfi)
            pSTFz =>STFz(lvl)%dataptr(mfi)

            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)
            
            pSTFx_viz =>this%ST_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz =>this%ST_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz =>this%ST_z_force%mf(lvl)%dataptr(mfi)

            pSTFx_viz_CSF =>this%CSF_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz_CSF =>this%CSF_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz_CSF =>this%CSF_z_force%mf(lvl)%dataptr(mfi)

            pVF   =>this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pSubVF=>this%fsvf%subVF%dataptr(mfi)
            pCurv =>this%fsvf%curv%dataptr(mfi)
            pSD   =>this%fsvf%SD%dataptr(mfi)
            ! Stresses are evaluated at cell faces, but they are stored at the cell center.
            ! It is still the normal positive faces that we compute from, so the forces are computed the same way
            bx=mfi%tilebox() 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                ! X Forces
                pSTFx(i,j,k,1)= (pSigma_x(i,j,k,1)-pSigma_x(i-1,j,k,1)) * dxi*dyi*dzi+ &
                                (pSigma_x(i,j,k,2)-pSigma_x(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFx(i,j,k,1) = pSTFx(i,j,k,1) + &
                                (pSigma_x(i,j,k,3)-pSigma_x(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=pVF(i,j,k,1)
                pSTFx(i,j,k,1) = pSTFx(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFx_viz(i,j,k,1) = pSTFx(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i-1:i,j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i-1:i,j,k,1)*pCurv(i-1:i,j,k,1))/mysurf
                pSTFx_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i-1,j,k,1))*dxi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))

                ! Y Forces
                pSTFy(i,j,k,1)= (pSigma_y(i,j,k,1)-pSigma_y(i-1,j,k,1)) * dxi*dyi*dzi + &
                                (pSigma_y(i,j,k,2)-pSigma_y(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFy(i,j,k,1) = pSTFy(i,j,k,1) + &
                                (pSigma_y(i,j,k,3)-pSigma_y(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=pVF(i,j,k,1)
                pSTFy(i,j,k,1) = pSTFy(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFy_viz(i,j,k,1) = pSTFy(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i,j-1:j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j-1:j,k,1)*pCurv(i,j-1:j,k,1))/mysurf
                pSTFy_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j-1,k,1))*dyi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))

                ! Z Forces
                pSTFz(i,j,k,1)= 0.0_WP
                if(.not. this%TwoD) then 
                    pSTFz(i,j,k,1)= (pSigma_z(i,j,k,1)-pSigma_z(i-1,j,k,1)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,2)-pSigma_z(i,j-1,k,2)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,3)-pSigma_z(i,j,k-1,3)) * dxi*dyi*dzi
                endif

                VF_f=pVF(i,j,k,1)
                pSTFz(i,j,k,1) = pSTFz(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFz_viz(i,j,k,1) = pSTFz(i,j,k,1)

                mycurv=0.0_WP
                mysurf=sum(pSD(i,j,k-1:k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j,k-1:k,1)*pCurv(i,j,k-1:k,1))/mysurf
                pSTFz_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j,k-1,1))*dzi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
            end do; end do; end do
        enddo 

        ! Fill same-level ghost cells, including periodic boundaries
        call STFx(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFy(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFz(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))

        call this%fsvf%amr%mfiter_destroy(mfi)  
        ! print *, "END update_surface_tension_forces"       
    end subroutine update_surface_tension_forces_pressure

    ! ============================================================================
    ! FACE PARABOLOID METHODS
    ! ============================================================================
    subroutine update_surface_tension_stresses_paraboloid(this)
        use irl_fortran_interface
        use f_PUNeigh_RectCub_class
        use amrpic_class, only: is_full,is_empty,cut_rectcub_pic,pic_container
        class(amrist), intent(inout) :: this
        type(PUST_RectCub_type) :: solver
        real(WP) :: dx,dy,dz
        integer :: lvl,i,j,k 
        integer :: i_in,j_in, k_in 
        integer :: shift_first_index,shift_second_index
        integer, dimension(1:3) :: shift_index_normal,shift_index_momentum,index
        real(WP), dimension(1:3) :: dvec,shift,face_normal
        real(WP), dimension(1:3) :: pressure_cell_center,velocity_cell_center,face_center 
        real(WP), dimension(1:3) :: force
        real(WP), dimension(1:3) :: P0,P1,P2,P3 
        type(PUNeigh_RectCub_type) :: neighborhood
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pPLIC
        ! Jibben Stuff
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pStatus
        integer :: ind, ii,jj,kk, icenter
        integer, dimension(1:3) :: lower,upper,size_stencil
        real(WP), dimension(1:3) :: datum, normal, quarter_size
        real(WP), dimension(3) :: lo,hi
        real(WP) :: vf_sample,count,normal_mag,liquid_in_cell,cell_volume_total,vf_cell
        type(pic_container), dimension(:,:,:,:), contiguous, pointer :: pPIC
        type(pic_container) :: interface_component 
        type(SeparatorVariant_type) :: interface_component_variant
        type(JibbenNeigh_type) :: jibben_neighborhood
        type(RectCub_type) :: cell
        type(PlanarSep_type) :: planar_sep
        type(Poly_type) :: polygon
        logical :: found_interface
        real(WP) :: cell_volume
        real(WP) :: liquid_volume
        real(WP) :: gas_volume
        real(WP) :: liquid_fraction
        real(WP) :: gas_fraction,weight
        ! HF Paraboloid Stuff
        real(WP), dimension(-3:3,-3:3,-3:3) :: VF_Stencil
        real(WP), dimension(1:3) :: stencil_center 
        integer :: Nx,Ny,Nz,status
        if (this%fsvf%amr%amRoot .and. .false.) then
            print *, "ENTERING update_surface_tension_stresses_paraboloid"
            print *, "Surface Tension Option: ",this%SurfaceTensionOption
            print *, "Paraboloid Option: ",this%ParaboloidOption
            print *, "Normal Option: ",this%NormalOption
        endif
        ! print *, "START update_surface_tension_stresses"
        lvl = this%fsvf%amr%maxlvl 
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        dvec = (/dx,dy,dz/)
        shift = dvec
        ! Create Neighborhood and Solver
        call new(neighborhood) 
        call new(solver)
        call setNeighborhood(solver,neighborhood)
        ! Create Jibben Neighborhoods
        call new(cell) 
        call new(polygon)
        call new(planar_sep)
        call new(jibben_neighborhood)
        call new(interface_component_variant)
        call reserve(jibben_neighborhood,48)
        ! Iterate Over Domain at Finest lvl 
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            ! print *,"GETTING POINTERS"
            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)
            pStatus => this%interface_status%mf(lvl)%dataptr(mfi)
            ! Get pointer to PLIC data
            pVF=>this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pPLIC=>this%fsvf%PLIC%dataptr(mfi)
            pPIC=>this%fsvf%PIC%dataptr(mfi)

            bx = mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSigma_x(i,j,k,1) = 0.0_WP
                pSigma_y(i,j,k,2) = 0.0_WP
                pSigma_z(i,j,k,3) = 0.0_WP

                pSigma_x(i,j,k,1) = 0.0_WP
                pSigma_y(i,j,k,2) = 0.0_WP
                pSigma_z(i,j,k,3) = 0.0_WP

                pSigma_x(i,j,k,1) = 0.0_WP
                pSigma_y(i,j,k,2) = 0.0_WP
                pSigma_z(i,j,k,3) = 0.0_WP

                pStatus(i,j,k,1) = -1.0_WP 
                ! Get Stresses 
                pressure_cell_center = (/this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz/)
                pressure_cell_center = pressure_cell_center + dvec/2
                do i_in = 1,3 
                    ! Set up shift to velocity cell
                    shift = (/0.0_WP,0.0_WP,0.0_WP/)  
                    shift(i_in) = dvec(i_in)/2
                    shift_index_momentum = (/0,0,0/)
                    shift_index_momentum(i_in) = 1
                    ! Move center to velocity cell we are looking at
                    velocity_cell_center = pressure_cell_center - shift
                    do j_in = 1,3 
                        force = (/0.0_WP,0.0_WP,0.0_WP/)
                        ! Shift from velocity cell center ot the face center we are looking at:
                        shift = (/0.0_WP,0.0_WP,0.0_WP/)  
                        shift(j_in) = dvec(j_in)/2
                        shift_index_normal = (/0,0,0/)
                        shift_index_normal(j_in) = 1
                        face_normal = (/0.0_WP,0.0_WP,0.0_WP/)
                        face_normal(j_in) = 1.0_WP
                        face_center = velocity_cell_center + shift
                        ! Now that we have the face center and normal direction (all positive normals)
                        ! we can use the pattern below to get a CCW orientation:
                        ! -- =>  +- => ++ => -+
                        ! The directions we apply this two are the directions perpendicular to our normal, in CCW order. This is to say if our directional order is:
                        ! (x,y,z) then we use  (y,z) for x normal, (z,x) for y normal, and (x,y) for z normal
                        ! This is where we define those directions, in indices
                        shift_first_index = mod(j_in,3)+1
                        shift_second_index = mod(j_in+1,3)+1
                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = -shift(shift_first_index)
                        shift(shift_second_index) = -shift(shift_second_index)
                        P0 = face_center + shift

                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = shift(shift_first_index)
                        shift(shift_second_index) = -shift(shift_second_index)
                        P1 = face_center + shift

                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = shift(shift_first_index)
                        shift(shift_second_index) = shift(shift_second_index)
                        P2 = face_center + shift

                        ! Apply to get first corner
                        shift = dvec/2     
                        shift(j_in) = 0.0_WP
                        shift(shift_first_index) = -shift(shift_first_index)
                        shift(shift_second_index) = shift(shift_second_index)
                        P3 = face_center + shift

                        ! Jibben Stuff
                        call setSize(jibben_neighborhood,0)
                        ind = 0 
                        found_interface = .false. 
                        ! Add Polygons to neighbhorhood
                        lower = (/i-1, j-1, k-1/)
                        upper = (/i+1, j+1, k+1/)
                        if (i_in.ne.j_in) then
                            lower(i_in) = lower(i_in) - 1
                            upper(j_in) = upper(j_in) + 1
                        endif
                        do kk=lower(3),upper(3); do jj = lower(2),upper(2); do ii = lower(1),upper(1)
                            ! Skip cells with no interface
                            if(is_full(pPLIC(ii,jj,kk,:)) .or. is_empty(pPLIC(ii,jj,kk,:))) cycle 
                            ! add polygon to neighborhood
                            call setNumberOfPlanes(planar_sep,1)
                            call setPlane(planar_sep,0,pPLIC(ii,jj,kk,1:3),pPLIC(ii,jj,kk,4))
                            lo=[this%fsvf%amr%xlo+real(ii  ,WP)*dx,this%fsvf%amr%ylo+real(jj  ,WP)*dy,this%fsvf%amr%zlo+real(kk  ,WP)*dz]
                            hi=[this%fsvf%amr%xlo+real(ii+1,WP)*dx,this%fsvf%amr%ylo+real(jj+1,WP)*dy,this%fsvf%amr%zlo+real(kk+1,WP)*dz]
                            call construct_2pt(cell,lo,hi)
                            call getPoly(cell, planar_sep,0,polygon)
                            if (getNumberOfVertices(polygon).ge.3) then
                                vf_sample = pVF(ii,jj,kk,1)
                                ! VF Weight
                                weight = 1.0_WP 
                                if(vf_sample .lt. 0.1_WP) then 
                                    weight = SIN(5.0_WP*Pi*vf_sample)**2
                                endif 
                                if(vf_sample .gt. 0.9_WP) then 
                                    weight = SIN(5.0_WP*Pi*(1.0_WP-vf_sample))**2
                                endif 
                                call addMember(jibben_neighborhood,polygon,weight)
                                ! Trap and set stencil center
                                if (ii.eq.i.and.jj.eq.j.and.kk.eq.k) then
                                    icenter=ind
                                    found_interface=.true.
                                    call setCenterOfStencil(jibben_neighborhood,icenter)
                                end if
                                ! Increment counter
                                ind=ind+1
                            end if
                        enddo; enddo; enddo
                        ! Get Datum and Normal
                        datum = face_center 
                        normal = (/0.0_WP,0.0_WP,0.0_WP/)
                        found_interface = .false.
                        count = 0.0_WP
                        liquid_in_cell = 0.0_WP 
                        cell_volume = 0.0_WP 
                        vf_cell = 0.0_WP
                        cell_volume_total = 0.0_WP
                        ! Create a cell centered at the face Center
                        if(i_in .eq. j_in) then 
                            index =(/i,j,k/)
                            vf_sample = pVF(index(1),index(2),index(3),1)
                            vf_cell = vf_sample 
                            if(vf_sample .gt. 1e-12 .and. vf_sample .lt. 1.0_WP - 1e-12) then 
                                normal = pPLIC(index(1),index(2),index(3),1:3)
                                found_interface = .true. 
                            endif
                        else
                            ! ========================== First Pressure Cell
                            index = (/i,j,k/)
                            vf_sample = pVF(index(1),index(2),index(3),1)
                            ! Construct quarter cell
                            ! Shift to quarter cell center
                            shift = 0.0_WP
                            shift(i_in) = 0.25_WP*dvec(i_in)
                            shift(j_in) = -0.25_WP*dvec(j_in)
                            ! Cell Size
                            quarter_size = dvec
                            quarter_size(i_in) = 0.5_WP*dvec(i_in)
                            quarter_size(j_in) = 0.5_WP*dvec(j_in)
                            ! Construct
                            call construct_2pt(cell, &
                                face_center + shift - 0.5_WP*quarter_size, &
                                face_center + shift + 0.5_WP*quarter_size)
                
                            lo = face_center + shift - 0.5_WP*quarter_size
                            hi = face_center + shift + 0.5_WP*quarter_size
                            ! Calculate total quarter-cell volume
                            cell_volume = calculateVolume(cell)
                            cell_volume_total = cell_volume_total + cell_volume
                            
                            ! VF work
                            if (vf_sample .ge. 1.0_WP - 1e-12_WP) then
                                ! Full liquid cell
                                liquid_in_cell = liquid_in_cell + cell_volume
                            else if (vf_sample .gt. 1e-12_WP) then
                                ! Mixed cell
                                normal = normal + pPLIC(index(1),index(2),index(3),1:3)
                                call cut_rectcub_pic(lo,hi,pPIC(index(1),index(2),index(3),1),liquid_volume)
                                liquid_in_cell = liquid_in_cell + liquid_volume
                                found_interface = .true.
                            endif
                            ! ========================== Second Pressure Cell
                            index = (/i,j,k/)
                            index = index+shift_index_normal
                            vf_sample = pVF(index(1),index(2),index(3),1)
                            ! Construct quarter cell
                            ! Shift to quarter cell center
                            shift = 0.0_WP
                            shift(i_in) = 0.25_WP*dvec(i_in)
                            shift(j_in) = 0.25_WP*dvec(j_in)
                            ! Cell Size
                            quarter_size = dvec
                            quarter_size(i_in) = 0.5_WP*dvec(i_in)
                            quarter_size(j_in) = 0.5_WP*dvec(j_in)
                            ! Construct
                            call construct_2pt(cell, &
                                face_center + shift - 0.5_WP*quarter_size, &
                                face_center + shift + 0.5_WP*quarter_size)
                
                            lo = face_center + shift - 0.5_WP*quarter_size
                            hi = face_center + shift + 0.5_WP*quarter_size
                            ! Calculate total quarter-cell volume
                            cell_volume = calculateVolume(cell)
                            cell_volume_total = cell_volume_total + cell_volume
                            
                            ! VF work
                            if (vf_sample .ge. 1.0_WP - 1e-12_WP) then
                                ! Full liquid cell
                                liquid_in_cell = liquid_in_cell + cell_volume
                            else if (vf_sample .gt. 1e-12_WP) then
                                ! Mixed cell
                                normal = normal + pPLIC(index(1),index(2),index(3),1:3)
                                call cut_rectcub_pic(lo,hi,pPIC(index(1),index(2),index(3),1),liquid_volume)
                                liquid_in_cell = liquid_in_cell + liquid_volume
                                found_interface = .true.
                            endif
                            ! ========================== Third Pressure Cell
                            index = (/i,j,k/)
                            index = index + shift_index_normal - shift_index_momentum 
                            vf_sample = pVF(index(1),index(2),index(3),1)
                            ! Construct quarter cell
                            ! Shift to quarter cell center
                            shift = 0.0_WP
                            shift(i_in) = -0.25_WP*dvec(i_in)
                            shift(j_in) = 0.25_WP*dvec(j_in)
                            ! Cell Size
                            quarter_size = dvec
                            quarter_size(i_in) = 0.5_WP*dvec(i_in)
                            quarter_size(j_in) = 0.5_WP*dvec(j_in)
                            ! Construct
                            call construct_2pt(cell, &
                                face_center + shift - 0.5_WP*quarter_size, &
                                face_center + shift + 0.5_WP*quarter_size)
                
                            lo = face_center + shift - 0.5_WP*quarter_size
                            hi = face_center + shift + 0.5_WP*quarter_size
                            ! Calculate total quarter-cell volume
                            cell_volume = calculateVolume(cell)
                            cell_volume_total = cell_volume_total + cell_volume
                            
                            ! VF work
                            if (vf_sample .ge. 1.0_WP - 1e-12_WP) then
                                ! Full liquid cell
                                liquid_in_cell = liquid_in_cell + cell_volume
                            else if (vf_sample .gt. 1e-12_WP) then
                                ! Mixed cell
                                normal = normal + pPLIC(index(1),index(2),index(3),1:3)
                                call cut_rectcub_pic(lo,hi,pPIC(index(1),index(2),index(3),1),liquid_volume)
                                liquid_in_cell = liquid_in_cell + liquid_volume
                                found_interface = .true.
                            endif
                            ! ========================== Fourth Pressure Cell
                            index = (/i,j,k/)
                            index = index - shift_index_momentum 
                            vf_sample = pVF(index(1),index(2),index(3),1)
                            ! Construct quarter cell
                            ! Shift to quarter cell center
                            shift = 0.0_WP
                            shift(i_in) = -0.25_WP*dvec(i_in)
                            shift(j_in) = -0.25_WP*dvec(j_in)
                            ! Cell Size
                            quarter_size = dvec
                            quarter_size(i_in) = 0.5_WP*dvec(i_in)
                            quarter_size(j_in) = 0.5_WP*dvec(j_in)
                            ! Construct
                            call construct_2pt(cell, &
                                face_center + shift - 0.5_WP*quarter_size, &
                                face_center + shift + 0.5_WP*quarter_size)
                
                            lo = face_center + shift - 0.5_WP*quarter_size
                            hi = face_center + shift + 0.5_WP*quarter_size
                            ! Calculate total quarter-cell volume
                            cell_volume = calculateVolume(cell)
                            cell_volume_total = cell_volume_total + cell_volume
                            
                            ! VF work
                            if (vf_sample .ge. 1.0_WP - 1e-12_WP) then
                                ! Full liquid cell
                                liquid_in_cell = liquid_in_cell + cell_volume
                            else if (vf_sample .gt. 1e-12_WP) then
                                ! Mixed cell
                                normal = normal + pPLIC(index(1),index(2),index(3),1:3)
                                call cut_rectcub_pic(lo,hi,pPIC(index(1),index(2),index(3),1),liquid_volume)
                                liquid_in_cell = liquid_in_cell + liquid_volume
                                found_interface = .true.
                            endif

                            ! Compute VF
                            if (cell_volume_total .gt. 0.0_WP) then
                                vf_cell = liquid_in_cell / cell_volume_total
                            else
                                vf_cell = 0.0_WP
                            endif
                        endif
                        vf_cell = min(vf_cell,1.0_WP)
                        vf_cell = max(vf_cell,0.0_WP)

                        if(found_interface) then 
                            normal_mag = sqrt(sum(normal**2))
                            if(normal_mag .gt. 1e-12) then 
                                normal = normal/normal_mag 
                            endif
                        else
                            normal = (/0.0_WP,0.0_WP,0.0_WP/)
                        endif
                        if(this%NormalOption .eq. 2) then 
                            ! Use Height Function Normal
                            ! Update Upper and lower for the proper stencils 
                            lower = (/-3,-3,-3/)
                            upper = (/3,3,3/)
                            size_stencil = (/7,7,7/)
                            if(i_in .ne. j_in) then 
                                ! In the momentum direction, we take one off the top
                                size_stencil(i_in) = size_stencil(i_in)-1
                                ! In the Normal direction, take one off the bottom 
                                size_stencil(j_in) = size_stencil(j_in)-1
                            endif
                            ! Get VF
                            do kk=lower(3),upper(3)
                            do jj=lower(2),upper(2)
                            do ii=lower(1),upper(1)
                                VF_Stencil(ii,jj,kk) = pVF(i+ii,j+jj,k+kk,1)
                            enddo
                            enddo
                            enddo
                            ! Remake Paraboloid
                            Nx = size_stencil(1)
                            Ny = size_stencil(2)
                            Nz = size_stencil(3)
                        endif
                        ! Build Jibben Interface
                        force = (/0.0_WP,0.0_WP,0.0_WP/)
                        if (found_interface .and. vf_cell .gt. 1e-12 .and. vf_cell .lt. 1.0_WP - 1e-12) then 
                            ! HF Normal
                            SELECT CASE(this%ParaboloidOption)
                            CASE(1)
                                if(this%NormalOption.eq. 2) then 
                                    call HF3D_LVIRA_Normal(VF_Stencil,size_stencil(1),size_stencil(2),size_stencil(3),normal)
                                endif
                                ! Localize Jibben Neighborhood
                                call setDelta(jibben_neighborhood,2.5_WP*(dx+dy+dz)/3.0_WP)
                                call localize(jibben_neighborhood,datum,normal)

                                call reconstructJibben3D(jibben_neighborhood,interface_component_variant)
                                ! Make cell
                                call construct_2pt(cell, &
                                    face_center - 0.5_WP*dvec, &
                                    face_center + 0.5_WP*dvec)
                                SELECT CASE(this%MatchingOption)
                                    CASE(2)
                                        ! print *,"MATCHING"
                                        call matchVolumeFraction(cell,vf_cell,interface_component_variant) 
                                    CASE DEFAULT
                                        ! print *,"NOT MATCHING"
                                END SELECT
                            CASE(2)
                                ! Height Function Paraboloid
                                 lower = (/-3,-3,-3/)
                                upper = (/3,3,3/)
                                size_stencil = (/7,7,7/)
                                if(i_in .ne. j_in) then 
                                    ! In the momentum direction, we take one off the top
                                    size_stencil(i_in) = size_stencil(i_in)-1
                                    ! In the Normal direction, take one off the bottom 
                                    size_stencil(j_in) = size_stencil(j_in)-1
                                endif
                                ! Get VF
                                do kk=lower(3),upper(3)
                                do jj=lower(2),upper(2)
                                do ii=lower(1),upper(1)
                                    VF_Stencil(ii,jj,kk) = pVF(i+ii,j+jj,k+kk,1)
                                enddo
                                enddo
                                enddo
                                ! Remake Paraboloid
                                Nx = size_stencil(1)
                                Ny = size_stencil(2)
                                Nz = size_stencil(3)
                                stencil_center = datum 
                                status = -100
                                call reconstructHF3D_Variant(VF_Stencil,stencil_center,dx,Nx,Ny,Nz,interface_component_variant,status)
                                pStatus(i,j,k,1) = status 
                                ! print *, "HF Status: ",i,j,k,i_in,j_in,status,pStatus(i,j,k,1) 
                                if (status.ne.2 .and. status.ne.3) then
                                    if(this%NormalOption.eq. 2) then 
                                        call HF3D_LVIRA_Normal(VF_Stencil,size_stencil(1),size_stencil(2),size_stencil(3),normal)
                                    endif
                                    ! Localize Jibben Neighborhood
                                    call setDelta(jibben_neighborhood,2.5_WP*(dx+dy+dz)/3.0_WP)
                                    call localize(jibben_neighborhood,datum,normal)

                                    call reconstructJibben3D(jibben_neighborhood,interface_component_variant)
                                    ! Make cell
                                    call construct_2pt(cell, &
                                        face_center - 0.5_WP*dvec, &
                                        face_center + 0.5_WP*dvec)
                                    SELECT CASE(this%MatchingOption)
                                        CASE(2)
                                            ! print *,"MATCHING"
                                            call matchVolumeFraction(cell,vf_cell,interface_component_variant) 
                                        CASE DEFAULT
                                            ! print *,"NOT MATCHING"
                                    END SELECT
                                endif
                            END SELECT
                            ! call new(interface_component_variant,interface_component)
                            call emptyNeighborhood(jibben_neighborhood)
                            call solveFaceParaboloid(solver,this%fsvf%sigma,P0,P1,P2,P3, interface_component_variant,this%PressureOption,this%MarangoniOption,force)
                        endif
                        ! Now that we have the face corners, run the code and get the force
                        ! if(this%fsvf%VF(i,j,k) .gt. 1e-12 .and. this%fsvf%VF(i,j,k) .lt. 1.0_WP - 1e-12) then 
                        ! print *, "Marangoni Option:",this%MarangoniOption
                        
                        
                        ! Now that we have the force, store it properly 
                        if(i_in .eq. 1) then 
                            pSigma_x(i,j,k,j_in) = force(i_in) 
                        elseif(i_in .eq. 2) then 
                            pSigma_y(i,j,k,j_in) = force(i_in) 
                        elseif (i_in .eq. 3) then 
                            pSigma_z(i,j,k,j_in) = force(i_in) 
                        endif 

                        ! print *, "==================================="
                        ! print *, "i_in,j_in: ",i_in,j_in
                        ! print *, "pressure_cell_center: ", pressure_cell_center
                        ! print *, "velocity_cell_center: ", velocity_cell_center
                        ! print *, "face_center: ", face_center 
                        ! print *, "shift_first_index: ", shift_first_index 
                        ! print *, "shift_second_index: ", shift_second_index 
                        ! print *, "P0: ", P0
                        ! print *, "P1: ", P1
                        ! print *, "P2: ", P2
                        ! print *, "P3: ", P3
                        ! write(*,'(A)', advance='no') "For Desmos: [("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='no') P0(shift_first_index), ",", P0(shift_second_index), "),("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='no') P1(shift_first_index), ",", P1(shift_second_index), "),("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='no') P2(shift_first_index), ",", P2(shift_second_index), "),("
                        ! write(*,'(F10.5, A, F10.5, A)', advance='yes') P3(shift_first_index), ",", P3(shift_second_index), ")]"
                        ! print *, "==================================="
                    enddo
                enddo
                ! print *, "OUT STRESS LOOP"
            end do; end do; end do
            ! print *,"OUT BOX LOOP"
        enddo 
        call this%ST_x_stresses%sync_lvl(lvl)
        call this%ST_y_stresses%sync_lvl(lvl)
        call this%ST_z_stresses%sync_lvl(lvl)
        call this%interface_status%sync_lvl(lvl)
        ! print *, "OUT MFI LOOP"
    end subroutine update_surface_tension_stresses_paraboloid 

    subroutine update_surface_tension_forces_paraboloid(this,STFx,STFy,STFz)
        use amrex_amr_module, only: amrex_multifab
        use amrex_interface, only: amrmfab_average_down_face
        implicit none 
        class(amrist), intent(inout) :: this
        type(amrex_multifab),dimension(:), allocatable, intent(inout) :: STFx,STFy,STFz
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        integer :: lvl,i,j,k
        real(WP) :: dxi,dyi,dzi,x,y,z,dx,dy,dz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx,pSTFy,pSTFz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz,pSTFy_viz,pSTFz_viz

        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz_CSF,pSTFy_viz_CSF,pSTFz_viz_CSF
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pSubVF,pCurv,pSD
        real(WP) :: VF_f,mysurf,mycurv
        ! print *, "START update_surface_tension_forces"
        call this%update_surface_tension_stresses_paraboloid()
        ! Here we are going to compute the CSF Force for comparision
        lvl = this%fsvf%amr%maxlvl 
        dxi=1.0_WP/this%fsvf%amr%dx(lvl); dyi=1.0_WP/this%fsvf%amr%dy(lvl); dzi=1.0_WP/this%fsvf%amr%dz(lvl)
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        ! print *, "DXI = ", dxi,dyi,dzi
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            pSTFx =>STFx(lvl)%dataptr(mfi)
            pSTFy =>STFy(lvl)%dataptr(mfi)
            pSTFz =>STFz(lvl)%dataptr(mfi)

            pSTFx_viz =>this%ST_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz =>this%ST_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz =>this%ST_z_force%mf(lvl)%dataptr(mfi)

            pSTFx_viz_CSF =>this%CSF_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz_CSF =>this%CSF_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz_CSF =>this%CSF_z_force%mf(lvl)%dataptr(mfi)

            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)

            pVF   =>this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pSubVF=>this%fsvf%subVF%dataptr(mfi)
            pCurv =>this%fsvf%curv%dataptr(mfi)
            pSD   =>this%fsvf%SD%dataptr(mfi)
            ! stresses are stored at cell centers
            ! X Faces
            bx=mfi%nodaltilebox(1) 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSTFx(i,j,k,1)= (pSigma_x(i,j,k,1)-pSigma_x(i-1,j,k,1)) * dxi*dyi*dzi+ &
                                (pSigma_x(i,j,k,2)-pSigma_x(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFx(i,j,k,1) = pSTFx(i,j,k,1) + &
                                (pSigma_x(i,j,k,3)-pSigma_x(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=0.5_WP*(pSubVF(i-1,j,k,2)+pSubVF(i,j,k,1))
                pSTFx(i,j,k,1) = pSTFx(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFx_viz(i,j,k,1) = pSTFx(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i-1:i,j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i-1:i,j,k,1)*pCurv(i-1:i,j,k,1))/mysurf
                pSTFx_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i-1,j,k,1))*dxi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))

            end do; end do; end do

            ! Y Faces
            bx=mfi%nodaltilebox(2) 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSTFy(i,j,k,1)= (pSigma_y(i,j,k,1)-pSigma_y(i-1,j,k,1)) * dxi*dyi*dzi + &
                                (pSigma_y(i,j,k,2)-pSigma_y(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFy(i,j,k,1) = pSTFy(i,j,k,1) + &
                                (pSigma_y(i,j,k,3)-pSigma_y(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=0.5_WP*(pSubVF(i,j-1,k,4)+pSubVF(i,j,k,3))
                pSTFy(i,j,k,1) = pSTFy(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFy_viz(i,j,k,1) = pSTFy(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i,j-1:j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j-1:j,k,1)*pCurv(i,j-1:j,k,1))/mysurf
                pSTFy_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j-1,k,1))*dyi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
            end do; end do; end do

            ! Z Faces
            bx=mfi%nodaltilebox(3) 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSTFz(i,j,k,1)= 0.0_WP
                if(.not. this%TwoD) then 
                    pSTFz(i,j,k,1)= (pSigma_z(i,j,k,1)-pSigma_z(i-1,j,k,1)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,2)-pSigma_z(i,j-1,k,2)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,3)-pSigma_z(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=0.5_WP*(pSubVF(i,j,k-1,6)+pSubVF(i,j,k,5))
                pSTFz(i,j,k,1) = pSTFz(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFz_viz(i,j,k,1) = pSTFz(i,j,k,1)

                mycurv=0.0_WP
                mysurf=sum(pSD(i,j,k-1:k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j,k-1:k,1)*pCurv(i,j,k-1:k,1))/mysurf
                pSTFz_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j,k-1,1))*dzi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
            end do; end do; end do
        enddo 

        ! Fill same-level ghost cells, including periodic boundaries
        call STFx(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFy(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFz(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))

        call this%fsvf%amr%mfiter_destroy(mfi)  
        ! print *, "END update_surface_tension_forces"       
    end subroutine update_surface_tension_forces_paraboloid

    ! ============================================================================
    ! Paraboloid methods in pressure cell
    ! ============================================================================
    subroutine update_surface_tension_stresses_pressure_paraboloid(this)
        use irl_fortran_interface
        use f_PUNeigh_RectCub_class
        use amrpic_class, only: is_full,is_empty,cut_rectcub_pic,pic_container
        class(amrist), intent(inout) :: this
        type(PUST_RectCub_type) :: solver
        real(WP) :: dx,dy,dz
        real(WP) :: adjacentVF
        integer :: lvl,i,j,k,count
        integer :: j_in, k_in 
        integer :: shift_first_index,shift_second_index
        real(WP), dimension(1:3) :: dvec,shift,face_normal
        real(WP), dimension(1:3) :: pressure_cell_center,velocity_cell_center,face_center 
        real(WP), dimension(1:3) :: force,force2
        real(WP), dimension(1:3) :: P0,P1,P2,P3 
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        integer, dimension(1:3) :: shift_index_normal
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pPLIC,pStatus
        type(pic_container), dimension(:,:,:,:), contiguous, pointer :: pPIC
        type(pic_container) :: interface_component,adjacent_interface_component
        type(SeparatorVariant_type) :: interface_component_variant,adjacent_interface_component_variant

        ! Jibben reconstruction variables
        integer :: ind,ii,jj,kk,icenter
        integer, dimension(1:3) :: lower,upper,size_stencil,index
        real(WP), dimension(1:3) :: datum,normal,half_size
        real(WP), dimension(3) :: lo,hi
        real(WP) :: vf_sample,normal_mag,liquid_in_cell,cell_volume_total,vf_cell
        real(WP) :: cell_volume,liquid_volume,weight
        logical :: found_interface
        integer :: Nx,Ny,Nz,status
        real(WP), dimension(1:3) :: stencil_center 
        ! IRL objects
        type(JibbenNeigh_type) :: jibben_neighborhood
        type(RectCub_type) :: cell
        type(PlanarSep_type) :: planar_sep
        type(Poly_type) :: polygon

        ! HF Paraboloid variables
        real(WP), dimension(-3:3,-3:3,-3:3) :: VF_Stencil
        ! print *, "START update_surface_tension_stresses"
        lvl = this%fsvf%amr%maxlvl 
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        dvec = (/dx,dy,dz/)
        ! Create Neighborhood and Solver
        call new(solver)

        ! Create Jibben Neighborhoods
        call new(cell) 
        call new(polygon)
        call new(planar_sep)
        call new(jibben_neighborhood)
        call reserve(jibben_neighborhood,48)
        call new(interface_component_variant)
        ! Iterate Over Domain at Finest lvl 
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            ! print *,"GETTING POINTERS"
            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)

            pVF =>  this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pPIC => this%fsvf%PIC%dataptr(mfi)
            pPLIC=> this%fsvf%PLIC%dataptr(mfi)

            pStatus => this%interface_status%mf(lvl)%dataptr(mfi)

            bx = mfi%tilebox()
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                pSigma_x(i,j,k,1) = 0.0_WP
                pSigma_y(i,j,k,2) = 0.0_WP
                pSigma_z(i,j,k,3) = 0.0_WP

                pSigma_x(i,j,k,1) = 0.0_WP
                pSigma_y(i,j,k,2) = 0.0_WP
                pSigma_z(i,j,k,3) = 0.0_WP

                pSigma_x(i,j,k,1) = 0.0_WP
                pSigma_y(i,j,k,2) = 0.0_WP
                pSigma_z(i,j,k,3) = 0.0_WP

                pStatus(i,j,k,1) = -1.0_WP 
                ! Get Stresses 
                pressure_cell_center = (/this%fsvf%amr%xlo+real(i  ,WP)*dx,this%fsvf%amr%ylo+real(j  ,WP)*dy,this%fsvf%amr%zlo+real(k  ,WP)*dz/)
                pressure_cell_center = pressure_cell_center + dvec/2
                do j_in = 1,3  ! J Corresponds to the normal of the face - 1=X,2=Y,3=Z
                    force = (/0.0_WP,0.0_WP,0.0_WP/)
                    ! Shift from velocity cell center ot the face center we are looking at:
                    shift = (/0.0_WP,0.0_WP,0.0_WP/) 
                    shift(j_in) = dvec(j_in)/2
                    shift_index_normal = (/0,0,0/)
                    shift_index_normal(j_in) = 1
                    face_normal = (/0.0_WP,0.0_WP,0.0_WP/)
                    face_normal(j_in) = 1.0_WP
                    face_center = pressure_cell_center + shift
                    ! Now that we have the face center and normal direction (all positive normals)
                    ! we can use the pattern below to get a CCW orientation:
                    ! -- =>  +- => ++ => -+
                    ! The directions we apply this two are the directions perpendicular to our normal, in CCW order. This is to say if our directional order is:
                    ! (x,y,z) then we use  (y,z) for x normal, (z,x) for y normal, and (x,y) for z normal
                    ! This is where we define those directions, in indices
                    shift_first_index = mod(j_in,3)+1
                    shift_second_index = mod(j_in+1,3)+1
                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = -shift(shift_first_index)
                    shift(shift_second_index) = -shift(shift_second_index)
                    P0 = face_center + shift

                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = shift(shift_first_index)
                    shift(shift_second_index) = -shift(shift_second_index)
                    P1 = face_center + shift

                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = shift(shift_first_index)
                    shift(shift_second_index) = shift(shift_second_index)
                    P2 = face_center + shift

                    ! Apply to get first corner
                    shift = dvec/2     
                    shift(j_in) = 0.0_WP
                    shift(shift_first_index) = -shift(shift_first_index)
                    shift(shift_second_index) = shift(shift_second_index)
                    P3 = face_center + shift
                    ! Jibben Stuff
                    call setSize(jibben_neighborhood,0)
                    ind = 0 
                    found_interface = .false. 
                    ! Add Polygons to neighbhorhood
                    lower = (/i-1, j-1, k-1/)
                    upper = (/i+1, j+1, k+1/)
                    upper(j_in) = upper(j_in) + 1
                    do kk=lower(3),upper(3); do jj = lower(2),upper(2); do ii = lower(1),upper(1)
                        ! Skip cells with no interface
                        if(is_full(pPLIC(ii,jj,kk,:)) .or. is_empty(pPLIC(ii,jj,kk,:))) cycle 
                        ! add polygon to neighborhood
                        call setNumberOfPlanes(planar_sep,1)
                        call setPlane(planar_sep,0,pPLIC(ii,jj,kk,1:3),pPLIC(ii,jj,kk,4))
                        lo=[this%fsvf%amr%xlo+real(ii  ,WP)*dx,this%fsvf%amr%ylo+real(jj  ,WP)*dy,this%fsvf%amr%zlo+real(kk  ,WP)*dz]
                        hi=[this%fsvf%amr%xlo+real(ii+1,WP)*dx,this%fsvf%amr%ylo+real(jj+1,WP)*dy,this%fsvf%amr%zlo+real(kk+1,WP)*dz]
                        call construct_2pt(cell,lo,hi)
                        call getPoly(cell, planar_sep,0,polygon)
                        if (getNumberOfVertices(polygon).ge.3) then
                            vf_sample = pVF(ii,jj,kk,1)
                            ! VF Weight
                            weight = 1.0_WP 
                            if(vf_sample .lt. 0.1_WP) then 
                                weight = SIN(5.0_WP*Pi*vf_sample)**2
                            endif 
                            if(vf_sample .gt. 0.9_WP) then 
                                weight = SIN(5.0_WP*Pi*(1.0_WP-vf_sample))**2
                            endif 
                            call addMember(jibben_neighborhood,polygon,weight)
                            ! Trap and set stencil center
                            if (ii.eq.i.and.jj.eq.j.and.kk.eq.k) then
                                icenter=ind
                                found_interface=.true.
                                call setCenterOfStencil(jibben_neighborhood,icenter)
                            end if
                            ! Increment counter
                            ind=ind+1
                        end if
                    enddo; enddo; enddo
                    ! Get Datum and Normal
                    datum = face_center 
                    normal = (/0.0_WP,0.0_WP,0.0_WP/)
                    found_interface = .false.
                    count = 0.0_WP
                    liquid_in_cell = 0.0_WP 
                    cell_volume = 0.0_WP 
                    vf_cell = 0.0_WP
                    cell_volume_total = 0.0_WP
                    ! ========================== First Pressure Cell
                    index = (/i,j,k/)
                    vf_sample = pVF(index(1),index(2),index(3),1)

                    ! Construct half cell
                    ! Shift to half-cell center
                    shift = 0.0_WP
                    shift(j_in) = -0.25_WP*dvec(j_in)

                    ! Cell Size
                    half_size = dvec
                    half_size(j_in) = 0.5_WP*dvec(j_in)

                    ! Construct
                    call construct_2pt(cell, &
                        face_center + shift - 0.5_WP*half_size, &
                        face_center + shift + 0.5_WP*half_size)

                    lo = face_center + shift - 0.5_WP*half_size
                    hi = face_center + shift + 0.5_WP*half_size

                    ! Calculate total half-cell volume
                    cell_volume = calculateVolume(cell)
                    cell_volume_total = cell_volume_total + cell_volume

                    ! VF work
                    if (vf_sample .ge. 1.0_WP - 1e-12_WP) then
                        ! Full liquid cell
                        liquid_in_cell = liquid_in_cell + cell_volume
                    else if (vf_sample .gt. 1e-12_WP) then
                        ! Mixed cell
                        normal = normal + pPLIC(index(1),index(2),index(3),1:3)
                        call cut_rectcub_pic(lo,hi,pPIC(index(1),index(2),index(3),1),liquid_volume)
                        liquid_in_cell = liquid_in_cell + liquid_volume
                        found_interface = .true.
                    endif
                    ! ========================== Second Pressure Cell
                    index = (/i,j,k/)
                    index = index + shift_index_normal
                    vf_sample = pVF(index(1),index(2),index(3),1)

                    ! Construct half cell
                    ! Shift to half-cell center
                    shift = 0.0_WP
                    shift(j_in) = 0.25_WP*dvec(j_in)

                    ! Cell Size
                    half_size = dvec
                    half_size(j_in) = 0.5_WP*dvec(j_in)

                    ! Construct
                    call construct_2pt(cell, &
                        face_center + shift - 0.5_WP*half_size, &
                        face_center + shift + 0.5_WP*half_size)

                    lo = face_center + shift - 0.5_WP*half_size
                    hi = face_center + shift + 0.5_WP*half_size

                    ! Calculate total half-cell volume
                    cell_volume = calculateVolume(cell)
                    cell_volume_total = cell_volume_total + cell_volume

                    ! VF work
                    if (vf_sample .ge. 1.0_WP - 1e-12_WP) then
                        ! Full liquid cell
                        liquid_in_cell = liquid_in_cell + cell_volume
                    else if (vf_sample .gt. 1e-12_WP) then
                        ! Mixed cell
                        normal = normal + pPLIC(index(1),index(2),index(3),1:3)
                        call cut_rectcub_pic(lo,hi,pPIC(index(1),index(2),index(3),1),liquid_volume)
                        liquid_in_cell = liquid_in_cell + liquid_volume
                        found_interface = .true.
                    endif

                    ! Compute VF
                    if (cell_volume_total .gt. 0.0_WP) then
                        vf_cell = liquid_in_cell / cell_volume_total
                    else
                        vf_cell = 0.0_WP
                    endif
                    vf_cell = min(vf_cell,1.0_WP)
                    vf_cell = max(vf_cell,0.0_WP)

                    if(found_interface) then 
                        normal_mag = sqrt(sum(normal**2))
                        if(normal_mag .gt. 1e-12) then 
                            normal = normal/normal_mag 
                        endif
                    else
                        normal = (/0.0_WP,0.0_WP,0.0_WP/)
                    endif
                    if(this%NormalOption .eq. 2) then 
                        ! Use Height Function Normal
                        ! Update Upper and lower for the proper stencils 
                        lower = (/-3,-3,-3/)
                        upper = (/3,3,3/)
                        size_stencil = (/7,7,7/)
                        ! In the Normal direction, take one off the bottom 
                        size_stencil(j_in) = size_stencil(j_in)-1
                        ! Get VF
                        do kk=lower(3),upper(3)
                        do jj=lower(2),upper(2)
                        do ii=lower(1),upper(1)
                            VF_Stencil(ii,jj,kk) = pVF(i+ii,j+jj,k+kk,1)
                        enddo
                        enddo
                        enddo
                        ! Remake Paraboloid
                        Nx = size_stencil(1)
                        Ny = size_stencil(2)
                        Nz = size_stencil(3)
                    endif

                    ! Build Jibben Interface
                    force = (/0.0_WP,0.0_WP,0.0_WP/)
                    if (found_interface .and. vf_cell .gt. 1e-12 .and. vf_cell .lt. 1.0_WP - 1e-12) then 
                        ! HF Normal
                        SELECT CASE(this%ParaboloidOption)
                        CASE(1)
                            if(this%NormalOption.eq. 2) then 
                                call HF3D_LVIRA_Normal(VF_Stencil,size_stencil(1),size_stencil(2),size_stencil(3),normal)
                            endif
                            ! Localize Jibben Neighborhood
                            call setDelta(jibben_neighborhood,2.5_WP*(dx+dy+dz)/3.0_WP)
                            call localize(jibben_neighborhood,datum,normal)

                            call reconstructJibben3D(jibben_neighborhood,interface_component_variant)
                            ! Make cell
                            call construct_2pt(cell, &
                                face_center - 0.5_WP*dvec, &
                                face_center + 0.5_WP*dvec)
                            SELECT CASE(this%MatchingOption)
                                CASE(2)
                                    ! print *,"MATCHING"
                                    call matchVolumeFraction(cell,vf_cell,interface_component_variant) 
                                CASE DEFAULT
                                    ! print *,"NOT MATCHING"
                            END SELECT
                        CASE(2)
                            ! Height Function Paraboloid
                            lower = (/-3,-3,-3/)
                            upper = (/3,3,3/)
                            size_stencil = (/7,7,7/)
                            ! In the Normal direction, take one off the bottom 
                            size_stencil(j_in) = size_stencil(j_in)-1
                            ! Get VF
                            do kk=lower(3),upper(3)
                            do jj=lower(2),upper(2)
                            do ii=lower(1),upper(1)
                                VF_Stencil(ii,jj,kk) = pVF(i+ii,j+jj,k+kk,1)
                            enddo
                            enddo
                            enddo
                            ! Remake Paraboloid
                            Nx = size_stencil(1)
                            Ny = size_stencil(2)
                            Nz = size_stencil(3)
                            stencil_center = datum 
                            status = -100
                            call reconstructHF3D_Variant(VF_Stencil,stencil_center,dx,Nx,Ny,Nz,interface_component_variant,status)
                            pStatus(i,j,k,1) = status

                            if (status.ne.2 .and. status.ne.3) then
                                if(this%NormalOption.eq. 2) then 
                                    call HF3D_LVIRA_Normal(VF_Stencil,size_stencil(1),size_stencil(2),size_stencil(3),normal)
                                endif
                                ! Localize Jibben Neighborhood
                                call setDelta(jibben_neighborhood,2.5_WP*(dx+dy+dz)/3.0_WP)
                                call localize(jibben_neighborhood,datum,normal)

                                call reconstructJibben3D(jibben_neighborhood,interface_component_variant)
                                ! Make cell
                                call construct_2pt(cell, &
                                    face_center - 0.5_WP*dvec, &
                                    face_center + 0.5_WP*dvec)
                                SELECT CASE(this%MatchingOption)
                                    CASE(2)
                                        ! print *,"MATCHING"
                                        call matchVolumeFraction(cell,vf_cell,interface_component_variant) 
                                    CASE DEFAULT
                                        ! print *,"NOT MATCHING"
                                END SELECT
                            endif
                        END SELECT
                        ! call new(interface_component_variant,interface_component)
                        call emptyNeighborhood(jibben_neighborhood)
                        call solveFaceParaboloid(solver,this%fsvf%sigma,P0,P1,P2,P3, interface_component_variant,this%PressureOption,this%MarangoniOption,force)
                    endif
                    
                    ! if(sqrt(sum(force**2)).gt. 1) then 
                    !     print *, "FORCE = ", force 
                    ! endif
                    ! Now that we have the force, store it properly 
                    pSigma_x(i,j,k,j_in) = force(1)
                    pSigma_y(i,j,k,j_in) = force(2)
                    pSigma_z(i,j,k,j_in) = force(3)
                enddo
                ! print *, "OUT STRESS LOOP"
            end do; end do; end do
            ! print *,"OUT BOX LOOP"
        enddo 
        call this%ST_x_stresses%sync_lvl(lvl)
        call this%ST_y_stresses%sync_lvl(lvl)
        call this%ST_z_stresses%sync_lvl(lvl)
        call this%interface_status%sync_lvl(lvl)
        ! print *, "OUT MFI LOOP"
    end subroutine update_surface_tension_stresses_pressure_paraboloid

    subroutine update_surface_tension_forces_pressure_paraboloid(this,STFx,STFy,STFz)
        use amrex_amr_module, only: amrex_multifab
        implicit none 
        class(amrist), intent(inout) :: this
        type(amrex_multifab),dimension(:), allocatable, intent(inout) :: STFx,STFy,STFz
        type(amrex_box) :: bx
        type(amrex_mfiter) :: mfi
        integer :: lvl,i,j,k
        real(WP) :: dxi,dyi,dzi,x,y,z,dx,dy,dz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSigma_x,pSigma_y,pSigma_z
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx,pSTFy,pSTFz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz,pSTFy_viz,pSTFz_viz

        real(WP), dimension(:,:,:,:), contiguous, pointer :: pSTFx_viz_CSF,pSTFy_viz_CSF,pSTFz_viz_CSF
        real(WP), dimension(:,:,:,:), contiguous, pointer :: pVF,pSubVF,pCurv,pSD
        real(WP) :: VF_f,mysurf,mycurv
        ! print *, "START update_surface_tension_forces"
        ! print *, "Before Stress Update"
        call this%update_surface_tension_stresses_pressure_paraboloid()
        ! print *, "After Stress Update"
        ! Here we are going to compute the CSF Force for comparision
        lvl = this%fsvf%amr%maxlvl 
        dxi=1.0_WP/this%fsvf%amr%dx(lvl); dyi=1.0_WP/this%fsvf%amr%dy(lvl); dzi=1.0_WP/this%fsvf%amr%dz(lvl)
        dx = this%fsvf%amr%dx(lvl)
        dy = this%fsvf%amr%dy(lvl)
        dz = this%fsvf%amr%dz(lvl)
        ! print *, "DXI = ", dxi,dyi,dzi
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())
            pSTFx =>STFx(lvl)%dataptr(mfi)
            pSTFy =>STFy(lvl)%dataptr(mfi)
            pSTFz =>STFz(lvl)%dataptr(mfi)

            pSigma_x => this%ST_x_stresses%mf(lvl)%dataptr(mfi)
            pSigma_y => this%ST_y_stresses%mf(lvl)%dataptr(mfi)
            pSigma_z => this%ST_z_stresses%mf(lvl)%dataptr(mfi)
            
            pSTFx_viz =>this%ST_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz =>this%ST_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz =>this%ST_z_force%mf(lvl)%dataptr(mfi)

            pSTFx_viz_CSF =>this%CSF_x_force%mf(lvl)%dataptr(mfi)
            pSTFy_viz_CSF =>this%CSF_y_force%mf(lvl)%dataptr(mfi)
            pSTFz_viz_CSF =>this%CSF_z_force%mf(lvl)%dataptr(mfi)

            pVF   =>this%fsvf%VF%mf(lvl)%dataptr(mfi)
            pSubVF=>this%fsvf%subVF%dataptr(mfi)
            pCurv =>this%fsvf%curv%dataptr(mfi)
            pSD   =>this%fsvf%SD%dataptr(mfi)
            ! Stresses are evaluated at cell faces, but they are stored at the cell center.
            ! It is still the normal positive faces that we compute from, so the forces are computed the same way
            bx=mfi%tilebox() 
            do k=bx%lo(3),bx%hi(3); do j=bx%lo(2),bx%hi(2); do i=bx%lo(1),bx%hi(1)
                ! X Forces
                pSTFx(i,j,k,1)= (pSigma_x(i,j,k,1)-pSigma_x(i-1,j,k,1)) * dxi*dyi*dzi+ &
                                (pSigma_x(i,j,k,2)-pSigma_x(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFx(i,j,k,1) = pSTFx(i,j,k,1) + &
                                (pSigma_x(i,j,k,3)-pSigma_x(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=pVF(i,j,k,1)
                pSTFx(i,j,k,1) = pSTFx(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFx_viz(i,j,k,1) = pSTFx(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i-1:i,j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i-1:i,j,k,1)*pCurv(i-1:i,j,k,1))/mysurf
                pSTFx_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i-1,j,k,1))*dxi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))

                ! Y Forces
                pSTFy(i,j,k,1)= (pSigma_y(i,j,k,1)-pSigma_y(i-1,j,k,1)) * dxi*dyi*dzi + &
                                (pSigma_y(i,j,k,2)-pSigma_y(i,j-1,k,2)) * dxi*dyi*dzi
                if(.not. this%TwoD) then 
                    pSTFy(i,j,k,1) = pSTFy(i,j,k,1) + &
                                (pSigma_y(i,j,k,3)-pSigma_y(i,j,k-1,3)) * dxi*dyi*dzi
                endif
                VF_f=pVF(i,j,k,1)
                pSTFy(i,j,k,1) = pSTFy(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFy_viz(i,j,k,1) = pSTFy(i,j,k,1)

                ! CSF
                mycurv=0.0_WP
                mysurf=sum(pSD(i,j-1:j,k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j-1:j,k,1)*pCurv(i,j-1:j,k,1))/mysurf
                pSTFy_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j-1,k,1))*dyi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))

                ! Z Forces
                pSTFz(i,j,k,1)= 0.0_WP
                if(.not. this%TwoD) then 
                    pSTFz(i,j,k,1)= (pSigma_z(i,j,k,1)-pSigma_z(i-1,j,k,1)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,2)-pSigma_z(i,j-1,k,2)) * dxi*dyi*dzi + &
                                    (pSigma_z(i,j,k,3)-pSigma_z(i,j,k-1,3)) * dxi*dyi*dzi
                endif

                VF_f=pVF(i,j,k,1)
                pSTFz(i,j,k,1) = pSTFz(i,j,k,1)/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
                pSTFz_viz(i,j,k,1) = pSTFz(i,j,k,1)

                mycurv=0.0_WP
                mysurf=sum(pSD(i,j,k-1:k,1)); if (mysurf.gt.0.0_WP) mycurv=sum(pSD(i,j,k-1:k,1)*pCurv(i,j,k-1:k,1))/mysurf
                pSTFz_viz_CSF(i,j,k,1)=this%fsvf%sigma*mycurv*(pVF(i,j,k,1)-pVF(i,j,k-1,1))*dzi/(this%fsvf%rhoL*VF_f+this%fsvf%rhoG*(1.0_WP-VF_f))
            end do; end do; end do
        enddo 

        ! Fill same-level ghost cells, including periodic boundaries
        call STFx(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFy(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFz(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))

        call this%fsvf%amr%mfiter_destroy(mfi)  
        ! print *, "END update_surface_tension_forces"       
    end subroutine update_surface_tension_forces_pressure_paraboloid

    !> Apply pre-built cell-centered fluxes to Q
   !> and reconstruct face velocities from the updated Q
   subroutine apply_surface_tension_paraboloid(this,scale,Fx,Fy,Fz)
    use amrex_amr_module, only: amrex_multifab
    implicit none

    class(amrist), intent(inout) :: this
    real(WP), intent(in) :: scale
    type(amrex_multifab), intent(in) :: Fx(0:),Fy(0:),Fz(0:)

    type(amrex_box) :: bx
    type(amrex_mfiter) :: mfi
    integer :: lvl,i,j,k

    real(WP), dimension(:,:,:,:), contiguous, pointer :: pQ,pFx,pFy,pFz

    ! do lvl=0,this%fsvf%amr%clvl()
    !     ! Cell-centered velocity
    !     call this%fsvf%Q%mf(lvl)%saxpy(scale,Fx(lvl),1,1,1,0)
    !     call this%fsvf%Q%mf(lvl)%saxpy(scale,Fy(lvl),1,2,1,0)
    !     call this%fsvf%Q%mf(lvl)%saxpy(scale,Fz(lvl),1,3,1,0)
    ! end do

    ! Traverse levels
    do lvl=0,this%fsvf%amr%clvl()

        ! Loop over tiles
        call this%fsvf%amr%mfiter_build(lvl,mfi)
        do while (mfi%next())

            ! Get pointers to data
            pQ =>this%fsvf%Q%mf(lvl)%dataptr(mfi)
            pFx=>Fx(lvl)%dataptr(mfi)
            pFy=>Fy(lvl)%dataptr(mfi)
            pFz=>Fz(lvl)%dataptr(mfi)

            ! Get cell-centered tile box
            bx=mfi%tilebox()

            ! Update cell-centered velocity
            do k=bx%lo(3),bx%hi(3)
                do j=bx%lo(2),bx%hi(2)
                    do i=bx%lo(1),bx%hi(1)

                    pQ(i,j,k,1)=pQ(i,j,k,1)+scale*pFx(i,j,k,1)
                    pQ(i,j,k,2)=pQ(i,j,k,2)+scale*pFy(i,j,k,1)
                    pQ(i,j,k,3)=pQ(i,j,k,3)+scale*pFz(i,j,k,1)

                    end do
                end do
            end do

        end do
        call this%fsvf%amr%mfiter_destroy(mfi)

    end do

    ! Synchronize Q ghost cells
    do lvl=0,this%fsvf%amr%clvl()
        call this%fsvf%Q%mf(lvl)%fill_boundary( &
            this%fsvf%amr%geom(lvl))
    end do
    
    ! Reconstruct face-centered velocities from Q
    call this%fsvf%get_face_velocity()
    ! Update Boundaries
   end subroutine apply_surface_tension_paraboloid
    ! ============================================================================
    ! ELLIPSOID METHODS
    ! ============================================================================
    subroutine update_surface_tension_stresses_ellipsoid(this)
        class(amrist), intent(inout) :: this
        print *, "This is the update_surface_tension_stresses_ellipsoid subroutine in the amrist module."
    end subroutine update_surface_tension_stresses_ellipsoid 

    subroutine update_surface_tension_forces_ellipsoid(this)
        class(amrist), intent(inout) :: this
        print *, "This is the update_surface_tension_forces_ellipsoid subroutine in the amrist module."
    end subroutine update_surface_tension_forces_ellipsoid 

    
    ! ==================================================================================
    ! Smoothing Methods
    ! ==================================================================================
    !> Apply 3D Laplacian smoothing to cell-centered surface tension forces.
    !>
    !> F_s(i,j,k) = 0.5 F(i,j,k)
    !>            + (1/12) [ F(i+1,j,k) + F(i-1,j,k)
    !>                     + F(i,j+1,k) + F(i,j-1,k)
    !>                     + F(i,j,k+1) + F(i,j,k-1) ]
    !>
    !> STFx, STFy, STFz are modified in place.
    subroutine apply_laplacian_smoothing(this, STFx, STFy, STFz)
        use amrex_amr_module, only: amrex_multifab
        implicit none
        class(amrist), intent(inout) :: this
        type(amrex_multifab), dimension(:), allocatable, intent(inout) :: &
            STFx, STFy, STFz
        type(amrex_multifab) :: STFx_smooth, STFy_smooth, STFz_smooth
        type(amrex_mfiter) :: mfi
        type(amrex_box) :: bx
        real(WP), dimension(:,:,:,:), contiguous, pointer :: &
            pFx, pFy, pFz
        real(WP), dimension(:,:,:,:), contiguous, pointer :: &
            pFx_s, pFy_s, pFz_s
        real(WP), parameter :: center_weight   = 0.5_WP
        real(WP), parameter :: neighbor_weight = 1.0_WP/12.0_WP
        integer :: lvl, i, j, k
        ! ============================================================
        ! Surface tension is calculated on the finest level
        ! ============================================================
        lvl = this%fsvf%amr%maxlvl
        ! print *, "LVL"
        ! ============================================================
        ! Build temporary cell-centered MultiFabs
        ! ============================================================
        call this%fsvf%amr%mfab_build(lvl, STFx_smooth, ncomp=1, nover=1)
        call this%fsvf%amr%mfab_build(lvl, STFy_smooth, ncomp=1, nover=1)
        call this%fsvf%amr%mfab_build(lvl, STFz_smooth, ncomp=1, nover=1)

        call STFx_smooth%setval(0.0_WP)
        call STFy_smooth%setval(0.0_WP)
        call STFz_smooth%setval(0.0_WP)
        ! print *, "Build"
        ! ============================================================
        ! Fill force ghost cells
        !
        ! Required because the stencil accesses:
        !   i +/- 1
        !   j +/- 1
        !   k +/- 1
        ! ============================================================
        call STFx(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFy(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFz(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        ! print *, "Fill Boundary"
        ! ============================================================
        ! Apply 3D Laplacian smoothing
        ! ============================================================

        call this%fsvf%amr%mfiter_build(lvl, mfi)
        ! print *, "mfiter build"
        do while (mfi%next())

            ! Original force fields
            pFx => STFx(lvl)%dataptr(mfi)
            pFy => STFy(lvl)%dataptr(mfi)
            pFz => STFz(lvl)%dataptr(mfi)

            ! Smoothed force fields
            pFx_s => STFx_smooth%dataptr(mfi)
            pFy_s => STFy_smooth%dataptr(mfi)
            pFz_s => STFz_smooth%dataptr(mfi)
            ! Cell-centered valid region
            bx = mfi%tilebox()

            do k = bx%lo(3), bx%hi(3)
                do j = bx%lo(2), bx%hi(2)
                    do i = bx%lo(1), bx%hi(1)

                        ! ================================================
                        ! X component
                        ! ================================================

                        pFx_s(i,j,k,1) = &
                                center_weight*pFx(i,j,k,1) &
                            + neighbor_weight*( &
                                    pFx(i+1,j,k,1) &
                                + pFx(i-1,j,k,1) &
                                + pFx(i,j+1,k,1) &
                                + pFx(i,j-1,k,1) &
                                + pFx(i,j,k+1,1) &
                                + pFx(i,j,k-1,1) )

                        ! print *, "X Smoothing"
                        ! ================================================
                        ! Y component
                        ! ================================================

                        ! pFy_s(i,j,k,1) = &
                        !         center_weight*pFy(i,j,k,1) &
                        !     + neighbor_weight*( &
                        !             pFy(i+1,j,k,1) &
                        !         + pFy(i-1,j,k,1) &
                        !         + pFy(i,j+1,k,1) &
                        !         + pFy(i,j-1,k,1) &
                        !         + pFy(i,j,k+1,1) &
                        !         + pFy(i,j,k-1,1) )

                        ! ! print *, "Y Smoothing"
                        ! ! ================================================
                        ! ! Z component
                        ! ! ================================================

                        ! pFz_s(i,j,k,1) = &
                        !         center_weight*pFz(i,j,k,1) &
                        !     + neighbor_weight*( &
                        !             pFz(i+1,j,k,1) &
                        !         + pFz(i-1,j,k,1) &
                        !         + pFz(i,j+1,k,1) &
                        !         + pFz(i,j-1,k,1) &
                        !         + pFz(i,j,k+1,1) &
                        !         + pFz(i,j,k-1,1) )
                        ! pFx_s(i,j,k,1) = pFx(i,j,k,1)
                        pFy_s(i,j,k,1) = pFy(i,j,k,1)
                        pFz_s(i,j,k,1) = pFz(i,j,k,1)
                        ! print *, "Z Smoothing"
                    end do
                end do
            end do

        end do

        call this%fsvf%amr%mfiter_destroy(mfi)


        ! ============================================================
        ! Copy smoothed values back into original force fields
        ! ============================================================

        call this%fsvf%amr%mfiter_build(lvl, mfi)

        do while (mfi%next())

        ! Original force fields
        pFx => STFx(lvl)%dataptr(mfi)
        pFy => STFy(lvl)%dataptr(mfi)
        pFz => STFz(lvl)%dataptr(mfi)

        ! Smoothed force fields
        pFx_s => STFx_smooth%dataptr(mfi)
        pFy_s => STFy_smooth%dataptr(mfi)
        pFz_s => STFz_smooth%dataptr(mfi)

        ! Only replace valid cell-centered values
        bx = mfi%tilebox()

        do k = bx%lo(3), bx%hi(3)
            do j = bx%lo(2), bx%hi(2)
                do i = bx%lo(1), bx%hi(1)

                    pFx(i,j,k,1) = pFx_s(i,j,k,1)
                    pFy(i,j,k,1) = pFy_s(i,j,k,1)
                    pFz(i,j,k,1) = pFz_s(i,j,k,1)

                end do
            end do
        end do

        end do

        call this%fsvf%amr%mfiter_destroy(mfi)


        ! ============================================================
        ! Refresh ghost cells after replacing the valid values
        ! ============================================================

        call STFx(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFy(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        call STFz(lvl)%fill_boundary(this%fsvf%amr%geom(lvl))
        ! print *, "Fill Boundary 2"

        ! ============================================================
        ! Destroy temporary MultiFabs
        ! ============================================================

        call this%fsvf%amr%mfab_destroy(STFx_smooth)
        call this%fsvf%amr%mfab_destroy(STFy_smooth)
        call this%fsvf%amr%mfab_destroy(STFz_smooth)
        ! print *, "Destoyred"
    end subroutine apply_laplacian_smoothing
end module amrist_class