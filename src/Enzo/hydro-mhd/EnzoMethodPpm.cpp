// See LICENSE_CELLO file for license and copyright information

/// @file     enzo_EnzoMethodPpm.cpp
/// @author   James Bordner (jobordner@ucsd.edu)
/// @date     Fri Apr  2 17:05:23 PDT 2010
/// @brief    Implements the EnzoMethodPpm class

#include "Cello/cello.hpp"
#include "Enzo/enzo.hpp"
#include "Enzo/hydro-mhd/hydro-mhd.hpp"

#include "Enzo/hydro-mhd/ppm_fortran/ppm_fortran.hpp"

#ifdef CONFIG_USE_CUDA
#  include "Enzo/gpu/macros_and_parameters.h"
#  include "Enzo/gpu/typedefs.h"
#  include "Enzo/gpu/Fluxes.h"
#  include "Enzo/gpu/CUDAUtil.h"
#  include "Enzo/gpu/SaveSubgridFluxCUDA.h"
#  include "Enzo/gpu/cuPPM.h"
#endif

//----------------------------------------------------------------------

EnzoMethodPpm::EnzoMethodPpm (bool store_fluxes_for_corrections,
                              ParameterGroup p)
  : Method("ppm"),
    comoving_coordinates_(enzo::cosmology() != nullptr),
    store_fluxes_for_corrections_(store_fluxes_for_corrections),
    diffusion_(p.value<bool>("diffusion", false)),
    flattening_(p.value<int>("flattening", 0)),
    pressure_free_(p.value<bool>("pressure_free", false)),
    steepening_(p.value<bool>("steepening", false)),
    use_minimum_pressure_support_
    ( p.value<bool>("use_minimum_pressure_support",false)),
    minimum_pressure_support_parameter_
    ( p.value<int>("minimum_pressure_support_parameter",100)),
    use_gpu_(p.value<bool>("use_gpu",false))
{
  this->set_courant(p.value<double>("courant",1.0));

  // check compatability with EnzoPhysicsFluidProps
  EnzoPhysicsFluidProps* fluid_props = enzo::fluid_props();
  const EnzoDualEnergyConfig& de_config = fluid_props->dual_energy_config();
  ASSERT("EnzoMethodPpm::EnzoMethodPpm",
         "selected formulation of dual energy formalism is incompatible",
         de_config.is_disabled() || de_config.bryan95_formulation());

  // technically, the PPM solver doesn't directly use any of the functionality
  // implemented by EnzoEOSIdeal, (it implements the required functionality in
  // fortran), but this check is here to ensure that the EOS is handled
  // consistently by different Methods in a given Enzo-E simulation
  ASSERT("EnzoMethodPpm::EnzoMethodPpm",
         "PPM solver is currently incompatible with a non-ideal EOS",
         fluid_props->eos_variant().holds_alternative<EnzoEOSIdeal>());

  const int rank = cello::rank();

  cello::define_field("density");
  cello::define_field("total_energy");
  cello::define_field("internal_energy");
  cello::define_field("pressure");
  if (rank >= 1) {
      cello::define_field("velocity_x");
      cello::define_field("acceleration_x");
  }
  if (rank >= 2) {
      cello::define_field("velocity_y");
      cello::define_field("acceleration_y");
  }
  if (rank >= 3) {
      cello::define_field("velocity_z");
      cello::define_field("acceleration_z");
  }

  // Initialize default Refresh object

  Refresh * refresh = cello::refresh(ir_post_);
  refresh->add_field("density");
  refresh->add_field("total_energy");
  refresh->add_field("internal_energy");
  refresh->add_field("pressure");
  refresh->add_field("velocity_x");
  refresh->add_field("velocity_y");
  refresh->add_field("velocity_z");
  refresh->add_field("acceleration_x");
  refresh->add_field("acceleration_y");
  refresh->add_field("acceleration_z");

  refresh->add_all_fields("color");

  refresh->set_min_face_rank(0);

}

//----------------------------------------------------------------------

void EnzoMethodPpm::pup (PUP::er &p)
{
  // NOTE: change this function whenever attributes change

  TRACEPUP;

  Method::pup(p);

  p | comoving_coordinates_;
  p | store_fluxes_for_corrections_;
  p | diffusion_;
  p | flattening_;
  p | pressure_free_;
  p | steepening_;
  p | use_minimum_pressure_support_;
  p | minimum_pressure_support_parameter_;
  p | use_gpu_;
}

//----------------------------------------------------------------------

void EnzoMethodPpm::compute ( Block * block) throw()
{

  bool single_flux_array = true;
  allocate_fluxes_(block, single_flux_array);

  if (block->is_leaf()) {

    EnzoBlock * enzo_block = enzo::block(block);

    // update_dual_energy_(block);

    // Get Field attributes

    Field field = enzo_block->data()->field();
    const int id = field.field_id("density");
    int mx,my,mz,gx,gy,gz;
    int m = field.attributes(id,&mx,&my,&mz,&gx,&gy,&gz);

    // Bypass PPM error tracking
    int num_ie_error = -1;
    int *ie_error_x = nullptr;
    int *ie_error_y = nullptr;
    int *ie_error_z = nullptr;

    //------------------------------
    // Prepare color field parameters
    //------------------------------

    int nc = field.groups()->size("color");

    // Initialize color_offsets
    std::vector<int> color_offsets;
    std::vector<enzo_float> color_field_list;

    get_color_offsets_(field,nc,m,color_offsets,color_field_list);

    enzo_float *density {nullptr};
    enzo_float *internal_energy {nullptr};
    enzo_float *total_energy {nullptr};
    enzo_float *velocity_x {nullptr};
    enzo_float *velocity_y {nullptr};
    enzo_float *velocity_z {nullptr};
    enzo_float *acceleration_x {nullptr};
    enzo_float *acceleration_y {nullptr};
    enzo_float *acceleration_z {nullptr};

    get_fields_
      (field,m,
       &density,
       &total_energy,
       &internal_energy,
       &velocity_x,
       &velocity_y,
       &velocity_z,
       &acceleration_x,
       &acceleration_y,
       &acceleration_z);

#ifdef CONFIG_USE_CUDA
    enzo_float *gpu_density {nullptr};
    enzo_float *gpu_internal_energy {nullptr};
    enzo_float *gpu_total_energy {nullptr};
    enzo_float *gpu_velocity_x {nullptr};
    enzo_float *gpu_velocity_y {nullptr};
    enzo_float *gpu_velocity_z {nullptr};
    enzo_float *gpu_acceleration_x {nullptr};
    enzo_float *gpu_acceleration_y {nullptr};
    enzo_float *gpu_acceleration_z {nullptr};
    if (use_gpu_) {
      gpu_get_fields_
        (field,m,
         &gpu_density,&gpu_total_energy,&gpu_internal_energy,
         &gpu_velocity_x,&gpu_velocity_y,&gpu_velocity_z,
         &gpu_acceleration_x,&gpu_acceleration_y,&gpu_acceleration_z);

      void * test_void;
      cello::cuda::cpu_to_gpu(density,gpu_density,m);
        }
#endif
    // Get fluid properties
    int idual;
    enzo_float gamma,dual_eta1,dual_eta2;
    get_fluid_properties(&gamma,&dual_eta1,&dual_eta2,&idual);

    // Set minimum support
    enzo_float minimum_support_energy_coefficient = 0;
    int retval = set_minimum_support_
      (enzo_block, minimum_support_energy_coefficient,
       minimum_pressure_support_parameter_, comoving_coordinates_);
    if (retval == ENZO_FAIL) {
      ERROR("EnzoMethodPpm::compute()",
            "set_minimum_support_() returned ENZO_FAIL");
    }

    // Set field floors

    enzo_float density_floor, pressure_floor;
    set_field_floors_(field, m, nc,
                      density, &density_floor, &pressure_floor,
                      color_field_list);

    /* allocate space for fluxes */

    int number_of_subgrids = 1;

    /* fix grid quantities so they are defined to at least 3 dims */

    /* allocate temporary space for solver (enough to fit 31 of the largest
       possible 2d slices plus 4*nc). */

    int m3[3];
    field.dimensions(field.field_id("density"),m3,m3+1,m3+2);
    int tempsize = std::max({ m3[0]*m3[1], m3[1]*m3[2], m3[2]*m3[0] });
    enzo_float *temp = new enzo_float[tempsize*(32+nc*4)];

    /* create and fill in arrays which are easier for the solver to
       understand. */

    const int size = number_of_subgrids*3*(18+2*nc) + 1;
    int * array = new int[size];
    std::fill_n(array,size,0);
    enzo_float * flux_array;
    int *leftface, *rightface, *istart, *jstart, *iend, *jend;
    int *dindex, *Eindex, *uindex, *vindex, *windex, *geindex, *colindex;
    int l3[3],u3[3];

    prepare_array_
      (enzo_block,nc, mx,my,mz,gx,gy,gz,
       single_flux_array, array, temp,
       &flux_array,
       &leftface, &rightface, &istart, &jstart, &iend, &jend,
       &dindex, &Eindex, &uindex, &vindex, &windex, &geindex, &colindex,
       l3,u3);

    //==================================================
    //    enzo_float *standard = SubgridFluxes[0]->LeftFluxes[0][0];

    /* If using comoving coordinates, multiply dx by a(n+1/2).
       In one fell swoop, this recasts the equations solved by solver
       in comoving form (except for the expansion terms which are taken
       care of elsewhere). */

    enzo_float cosmo_a = 1.0, cosmo_dadt = 0.0;

    EnzoPhysicsCosmology * cosmology = enzo::cosmology();

    enzo_float time = enzo_block->time();
    enzo_float dt   = enzo_block->dt();
    if (comoving_coordinates_) {
      cosmology->compute_expansion_factor(&cosmo_a, &cosmo_dadt, time+0.5*dt);
    }

    ASSERT ("EnzoMethodPpm::compute()",
            "comoving_coordinates enabled but missing EnzoPhysicsCosmology",
            ! (comoving_coordinates_ && (cosmology == nullptr)) );

    /* Create a cell width array to pass (and convert to absolute coords). */

    double h3[3];
    enzo_block->cell_width(h3,h3+1,h3+2);
    enzo_float * CellWidthTemp[3];

    int rank = cello::rank();

    for (int dim = 0; dim < MAX_DIMENSION; dim++) {
      CellWidthTemp[dim] = new enzo_float [m3[dim]];
      if (dim < rank) {
        for (int i=0; i<m3[dim]; i++)
          CellWidthTemp[dim][i] = (cosmo_a*h3[dim]);
      } else {
        for (int i=0; i<m3[dim]; i++)
          CellWidthTemp[dim][i] = 1.0;
      }
    }

    /* call a Fortran routine to actually compute the hydro equations
       on this grid.
       Notice that it is hard-wired for three dimensions, but it does
       the right thing for < 3 dimensions. */
    /* note: Start/EndIndex are zero based */

    int gravity_on = (acceleration_x != nullptr) ? 1 : 0;

    int iconsrec = 0;
    int iposrec = 0;

    int error = 0;
    int cycle = enzo_block->state()->cycle();

    // convert the dtype of a couple of arguments:
    int diffusion_int = diffusion_;
    int pressure_free_int = pressure_free_;
    int steepening_int = steepening_;

    FluxData * flux_data = block->data()->flux_data();
    FORTRAN_NAME(ppm_de)
      (
       density, total_energy, velocity_x, velocity_y, velocity_z,
       internal_energy,
       &gravity_on,
       acceleration_x,
       acceleration_y,
       acceleration_z,
       &gamma, &dt, &cycle,
       CellWidthTemp[0], CellWidthTemp[1], CellWidthTemp[2],
       &rank,
       m3, m3+1, m3+2,
       l3,u3,
       &flattening_,
       &pressure_free_int,
       &iconsrec, &iposrec,
       &diffusion_int, &steepening_int,
       &idual, &dual_eta1, &dual_eta2,
       &number_of_subgrids, leftface, rightface,
       istart, iend, jstart, jend,
       flux_array, dindex, Eindex, uindex, vindex, windex,
       geindex, temp,
       &nc, color_field_list.data(), color_offsets.data(),
       colindex, &pressure_floor, &density_floor,
       &error, ie_error_x,ie_error_y,ie_error_z,&num_ie_error
       );

    // Copy color_field_list back to color fields
    for (int ic=0; ic<nc; ic++) {
      const std::string & field_name = field.groups()->item("color",ic);
      const enzo_float * field_src = &color_field_list[ic*m];
      enzo_float *       field_dst = field.values(field_name);
      std::copy_n(field_src,m,field_dst);
    }

    for (int dim = 0; dim < MAX_DIMENSION; dim++) {
      delete [] CellWidthTemp[dim];
    }

    /* deallocate temporary space for solver */

    delete [] temp;
    if (rank < 2) delete [] velocity_y;
    if (rank < 3) delete [] velocity_z;

    delete [] array;

    //  delete [] color_offsets;

  }

  block->compute_done();

}

//----------------------------------------------------------------------

double EnzoMethodPpm::timestep ( Block * block ) throw()
{

  EnzoBlock * enzo_block = enzo::block(block);

  enzo_float cosmo_a = 1.0, cosmo_dadt=0.0;

  EnzoPhysicsCosmology * cosmology = enzo::cosmology();

  ASSERT ("EnzoMethodPpm::timestep()",
          "comoving_coordinates enabled but missing EnzoPhysicsCosmology",
          ! (comoving_coordinates_ && (cosmology == NULL)) );

  if (comoving_coordinates_) {

    enzo_float time = (enzo_float)enzo_block->time();
    cosmology->compute_expansion_factor (&cosmo_a, &cosmo_dadt, time);

  }

  enzo_float dtBaryons = ENZO_HUGE_VAL;

  /* Compute the pressure. */

  enzo_float gamma = enzo::fluid_props()->gamma();

  EnzoComputePressure compute_pressure(gamma, comoving_coordinates_);
  compute_pressure.compute(enzo_block);

  Field field = enzo_block->data()->field();

  int rank = cello::rank();

  enzo_float * density    = field.values("density");
  enzo_float * velocity_x = field.values("velocity_x");
  enzo_float * velocity_y = field.values("velocity_y");
  enzo_float * velocity_z = field.values("velocity_z");
  enzo_float * pressure =   field.values("pressure");

  /* calculate minimum timestep */

  int pressure_free_int = pressure_free_;

  int mx,my,mz, gx,gy,gz;
  const int id = field.field_id("density");
  field.attributes(id,&mx,&my,&mz,&gx,&gy,&gz);

  int ixm = gx;
  int iym = gy;
  int izm = gz;

  int ixp = mx - gx - 1;
  int iyp = my - gy - 1;
  int izp = mz - gz - 1;

  double hxd,hyd,hzd;
  enzo_block->cell_width(&hxd,&hyd,&hzd);
  enzo_float hx=hxd ,hy=hyd, hz=hzd;

  FORTRAN_NAME(calc_dt)(&rank,
                        &mx, &my, &mz,
                        &ixm, &ixp, &iym, &iyp, &izm, &izp,
                        &hx,&hy,&hz,
                        &gamma, &pressure_free_int, &cosmo_a,
                        density, pressure,
                        velocity_x,
                        velocity_y,
                        velocity_z,
                        &dtBaryons);

  TRACE1 ("dtBaryons: %f",dtBaryons);

  dtBaryons *= courant_;

  double dt = dtBaryons;

  return dt;
}

//======================================================================

void EnzoMethodPpm::allocate_fluxes_(Block * block,
                                     bool single_flux_array)
{
  if (store_fluxes_for_corrections_) {

    Field field = block->data()->field();

    auto field_names = field.groups()->group_list("conserved");
    const int nf = field_names.size();
    std::vector<int> field_list;
    field_list.resize(nf);
    for (int i=0; i<nf; i++) {
      field_list[i] = field.field_id(field_names[i]);
    }

    int nx,ny,nz;
    field.size(&nx,&ny,&nz);
    block->data()->flux_data()->allocate(nx,ny,nz,field_list,single_flux_array);
  }
}

//----------------------------------------------------------------------

void EnzoMethodPpm::update_dual_energy_(Block * block)
{
  // (this should go in interpolation / restriction not here)
  //
  // // restore energy consistency if dual energy formalism used
  //
  if (enzo::fluid_props()->dual_energy_config().bryan95_formulation()) {
    int mx,my,mz;
    Field field = block->data()->field();
    const int m = field.dimensions(0,&mx,&my,&mz);
    enzo_float * ie = (enzo_float*) field.values("internal_energy");
    enzo_float * te = (enzo_float*) field.values("total_energy");
    enzo_float * vxa = (enzo_float*) field.values("velocity_x");
    enzo_float * vya = (enzo_float*) field.values("velocity_y");
    enzo_float * vza = (enzo_float*) field.values("velocity_z");
    const int rank = cello::rank();
    if (rank == 1) {
      for (int i=0; i<m; i++) {
        const enzo_float vx = vxa[i]*vxa[i];
        te[i] = ie[i] + 0.5*(vx*vx);
      }
    } else if (rank == 2) {
      for (int i=0; i<m; i++) {
        const enzo_float vx = vxa[i]*vxa[i];
        const enzo_float vy = vya[i]*vya[i];
        te[i] = ie[i] + 0.5*(vx*vx+vy*vy);
      }
    } else if (rank == 3) {
      for (int i=0; i<m; i++) {
        const enzo_float vx = vxa[i]*vxa[i];
        const enzo_float vy = vya[i]*vya[i];
        const enzo_float vz = vza[i]*vza[i];
        te[i] = ie[i] + 0.5*(vx*vx+vy*vy+vz*vz);
      }
    }
  }
}

//----------------------------------------------------------------------

void EnzoMethodPpm::get_color_offsets_
(Field field,int nc, int m,
 std::vector<int> & color_offsets,
 std::vector<enzo_float> & color_field_list)
{
  color_offsets.resize(nc);
  for (int ic=0; ic<nc; ic++) {
    color_offsets[ic] = ic*m;
  }

  // Copy color fields to single color_field_list
  color_field_list.resize(m*nc);
  for (int ic=0; ic<nc; ic++) {
    const std::string & field_name = field.groups()->item("color",ic);
    const enzo_float * field_src = field.values(field_name);
    enzo_float *       field_dst = &color_field_list[ic*m];
    std::copy_n(field_src,m,field_dst);
  }
}

//----------------------------------------------------------------------

void EnzoMethodPpm::get_fields_
(Field field, int m,
 enzo_float ** density,
 enzo_float ** total_energy,
 enzo_float ** internal_energy,
 enzo_float ** velocity_x,
 enzo_float ** velocity_y,
 enzo_float ** velocity_z,
 enzo_float ** acceleration_x,
 enzo_float ** acceleration_y,
 enzo_float ** acceleration_z)
{
  *density         = field.values("density");
  *total_energy    = field.values("total_energy");
  *internal_energy = field.values("internal_energy");

  // velocity_x must exist, but if y & z aren't present, then create
  // blank buffers for them (since the solver needs to advect
  // something).

  *velocity_x = field.values("velocity_x");
  *velocity_y = field.values("velocity_y");
  *velocity_z = field.values("velocity_z");

  if (cello::rank() < 2) {
    *velocity_y = new enzo_float[m];
    std::fill_n(*velocity_y,m,0.0);
  }

  if (cello::rank() < 3) {
    *velocity_z = new enzo_float[m];
    std::fill_n(*velocity_z,m,0.0);
  }

  *acceleration_x = field.values("acceleration_x");
  *acceleration_y = field.values("acceleration_y");
  *acceleration_z = field.values("acceleration_z");
}

//----------------------------------------------------------------------

#ifdef CONFIG_USE_CUDA

void EnzoMethodPpm::gpu_get_fields_
(Field field, int m,
 enzo_float ** gpu_density,
 enzo_float ** gpu_total_energy,
 enzo_float ** gpu_internal_energy,
 enzo_float ** gpu_velocity_x,
 enzo_float ** gpu_velocity_y,
 enzo_float ** gpu_velocity_z,
 enzo_float ** gpu_acceleration_x,
 enzo_float ** gpu_acceleration_y,
 enzo_float ** gpu_acceleration_z)
{
  *gpu_density = cello::cuda::allocate_array(m);
  cello::cuda::print_sum(*gpu_density,m);
}

#endif
//----------------------------------------------------------------------

void EnzoMethodPpm::get_fluid_properties
(enzo_float * gamma,
 enzo_float * dual_eta1,
 enzo_float * dual_eta2,
 int * idual)
{
    const EnzoPhysicsFluidProps* fluid_props = enzo::fluid_props();
    *gamma = fluid_props->gamma();

    const bool l_dual =
      fluid_props->dual_energy_config().bryan95_formulation
      (dual_eta1, dual_eta2);

    *idual = l_dual ? 1 : 0;
}

//----------------------------------------------------------------------

int EnzoMethodPpm::set_minimum_support_
(EnzoBlock * block,
 enzo_float &minimum_support_energy_coefficient,
 enzo_float minimum_pressure_support_parameter,
 bool comoving_coordinates)
{
  if (! (use_minimum_pressure_support_ &&
         (block->level() == cello::max_level()))) return ENZO_SUCCESS;

  Field field = block->data()->field();
  if (field.num_permanent() > 0) {  // TODO: revisit if-clause. This could be
                                    // improved. (plus we probably want to
                                    // report an error when false)

    /* Compute cosmology factors. */

    enzo_float cosmo_a = 1.0, cosmo_dadt = 0.0;

    EnzoPhysicsCosmology * cosmology = enzo::cosmology();

    ASSERT ("EnzoMethodPpm::set_minimum_support_()",
            "comoving_coordinates enabled but missing EnzoPhysicsCosmology",
            ! (comoving_coordinates && (cosmology == NULL)) );

    if (comoving_coordinates) {
          cosmology ->compute_expansion_factor
            (&cosmo_a, &cosmo_dadt, block->state()->time());
    }

    /* Determine the size of the grids. */

    const int GridRank = cello::rank();

    int dim, size = 1, i;

    size = field.dimensions(field.field_id("density"));
    enzo_float * density         = field.values("density");
    enzo_float * total_energy    = field.values("total_energy");
    enzo_float * internal_energy = field.values("internal_energy");
    enzo_float * velocity_x      = field.values("velocity_x");
    enzo_float * velocity_y      = field.values("velocity_y");
    enzo_float * velocity_z      = field.values("velocity_z");

    // Set minimum specific internal energy (aka gas energy)
    //
    // minimum pressure support sets the specific thermal energy such that
    //   lambda_J >= sqrt(K) * CellWidth
    // where lambda_J is the Jeans length or c_s * sqrt(pi / (G * rho)) and K
    // is MinimumPressureSupportParameter
    //
    // We can manipulate this inequality:
    //   c_s * sqrt(pi / (G * rho)) >= sqrt(K) * CellWidth
    //   c_s^2 *  pi / (G * rho) >= K * CellWidth^2
    //   gamma * (gamma - 1) * eint * pi / (G * rho) >= K * CellWidth^2
    //   eint >= G * K * CellWidth^2 * rho / (pi * gamma * (gamma - 1))
    //   eint >= minimum_support_energy_coefficient * rho
    //
    // I'm don't totally understand where the extra CosmoFactor comes in...
    // that was here earlier

    double hxd,hyd,hzd;
    block->cell_width(&hxd,&hyd,&hzd);
    enzo_float hx=hxd ,hy=hyd, hz=hzd;

    ASSERT("EnzoMethodPpm::set_minimum_support_()",
           "This function currently requires that cells are perfect cubes. "
           "The cell-widths are NOT all equal",
           enzo_utils::consistent_cube_cellwidths(hx,hy,hz));

    // TODO: Consider what kind of assumptions are made right here
    //       about cell shapes (are we assuming that each side is the
    //       same length?)  -> If this isn't a problem, add a
    //       clarifying comment!

    const enzo_float gamma = enzo::fluid_props()->gamma();
    enzo_float CosmoFactor = 1.0/cosmo_a;
    minimum_support_energy_coefficient =
      enzo::grav_constant_codeU() / (cello::pi * (gamma*(gamma-1.0))) *
      CosmoFactor * minimum_pressure_support_parameter *
      hx*hx;

    /* PPM: set GE. */

    const EnzoDualEnergyConfig& de_config
        = enzo::fluid_props()->dual_energy_config();
    bool uses_dual_energy_formalism;
    if (de_config.bryan95_formulation()){
      uses_dual_energy_formalism = true;
    } else if (de_config.is_disabled()){
      uses_dual_energy_formalism = false;
    } else { // de_config.modern_formulation() == true
      // it's unlikely that there would be issues, but raise error to be safe
      ERROR("EnzoMethodPpm::set_minimum_support_()",
            "the method is untested with this formulation of the dual "
            "energy formalism");
      uses_dual_energy_formalism = true;
    }

    if (uses_dual_energy_formalism) {
      for (i = 0; i < size; i++)
        internal_energy[i] = std::max
          (internal_energy[i],
           minimum_support_energy_coefficient*density[i]);
      if (GridRank != 3) return ENZO_FAIL;
      for (i = 0; i < size; i++)
        total_energy[i] =
          std::max((enzo_float)
              (  internal_energy[i] +
                 0.5*(velocity_x[i]*velocity_x[i] +
                      velocity_y[i]*velocity_y[i] +
                      velocity_z[i]*velocity_z[i])),
              total_energy[i]);
    } else {
      fprintf(stderr, "not implemented.\n");
      return ENZO_FAIL;
    }
  } // end: if (field.num_permanent() > 0)
  return ENZO_SUCCESS;
}

//----------------------------------------------------------------------

void EnzoMethodPpm::set_field_floors_
(Field field, int m, int nc, enzo_float * density,
 enzo_float * density_floor,
 enzo_float * pressure_floor,
 std::vector<enzo_float> & color_field_list)
{
  const EnzoFluidFloorConfig& fluid_floor_config
    = enzo::fluid_props()->fluid_floor_config();

  *density_floor = fluid_floor_config.has_density_floor() ?
    fluid_floor_config.density() : 0.0;
  *pressure_floor = fluid_floor_config.has_pressure_floor() ?
    fluid_floor_config.pressure() : 0.0;

  if (*density_floor > 0.0) {
    for (int i=0; i<m; i++) {

      if (density[i] < *density_floor) {
        double density_orig = density[i];
        density[i] = *density_floor;
        double density_ratio = *density_floor / density_orig;

        // rescale color fields to account for change in
        // baryon mass from enforcing density floor
        for (int ic = 0; ic < nc; ic++){
          enzo_float * cfield = &color_field_list[ic];
          cfield[i] *= density_ratio;
        }
      }
    }
  }
}

//----------------------------------------------------------------------

void EnzoMethodPpm::prepare_array_
(
 Block * block,
 int nc,
 int mx, int my, int mz,
 int gx, int gy, int gz,
 int single_flux_array,
 int * array, enzo_float * temp,
 enzo_float ** flux_array,
 int **leftface,
 int **rightface,
 int **istart,
 int **jstart,
 int **iend,
 int **jend,
 int **dindex,
 int **Eindex,
 int **uindex,
 int **vindex,
 int **windex,
 int **geindex,
 int **colindex,
 int *l3, int *u3
)
{
  Field field = block->data()->field();
  int * p = array;
  *leftface  = p; p+=3;
  *rightface = p; p+=3;
  *istart    = p; p+=3;
  *jstart    = p; p+=3;
  *iend      = p; p+=3;
  *jend      = p; p+=3;
  *dindex    = p; p+=3*2; // 3 axes 2 faces
  *Eindex    = p; p+=3*2;
  *uindex    = p; p+=3*2;
  *vindex    = p; p+=3*2;
  *windex    = p; p+=3*2;
  *geindex   = p; p+=3*2;
  *colindex  = p; p+=3*2*nc;

  // Offsets computed from the "standard" pointer to the start of each
  // flux data

  FluxData * flux_data = block->data()->flux_data();

  *flux_array = (single_flux_array) ? flux_data->flux_array() : temp;

  if (*flux_array == nullptr) *flux_array = temp; // required if flux_correction not used

  //  enzo_float * flux_array = temp;

  l3[0] = gx;
  l3[1] = gy;
  l3[2] = gz;
  u3[0] = mx-gx-1;
  u3[1] = my-gy-1;
  u3[2] = mz-gz-1;

  const int nf = flux_data->num_fields();

  int index_color = 0; 
  int rank = cello::rank();
  for (int i_f=0; i_f<nf; i_f++) {
    int * flux_index = 0;
    const int index_field = flux_data->index_field(i_f);
    const std::string field_name = field.field_name(index_field);

    if (field_name == "density")         flux_index = *dindex;
    if (field_name == "velocity_x")      flux_index = *uindex;
    if (field_name == "velocity_y")      flux_index = *vindex;
    if (field_name == "velocity_z")      flux_index = *windex;
    if (field_name == "total_energy")    flux_index = *Eindex;
    if (field_name == "internal_energy") flux_index = *geindex;

    if (field.groups()->is_in(field_name,"color")) {
      flux_index = *colindex + 3*2*index_color;
      index_color++;
    }
    for (int axis=0; axis<rank; axis++) {
      (*leftface)[axis] = l3[axis];
      (*rightface)[axis] = u3[axis];

      const int axis_i = (axis == 0) ? 1 : 0;
      const int axis_j = (axis == 2) ? 1 : 2;
      (*istart)[axis] = l3[axis_i];
      (*jstart)[axis] = l3[axis_j];
      (*iend)[axis] = u3[axis_i];
      (*jend)[axis] = u3[axis_j];

      for (int face=0; face<2; face++) {
        FaceFluxes * ff_b = flux_data->block_fluxes(axis,face,i_f);
        flux_index[axis*2+face] =
          ff_b->flux_array() - *flux_array;
      }
    }
  }

}
