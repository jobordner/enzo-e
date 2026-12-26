// See LICENSE_CELLO file for license and copyright information

/// @file     enzo_EnzoMethodPpm.hpp
/// @author   James Bordner (jobordner@ucsd.edu) 
/// @date     Thu Apr  1 16:14:38 PDT 2010
/// @brief    [\ref Enzo] Implementation of Enzo PPM hydro method

#ifndef ENZO_ENZO_METHOD_PPM_HPP
#define ENZO_ENZO_METHOD_PPM_HPP

#ifdef CONFIG_USE_CUDA
#  include "Enzo/gpu/gpu.hpp"
#endif

class EnzoMethodPpm : public Method {

  /// @class    EnzoMethodPpm
  /// @ingroup  Enzo
  /// @brief    [\ref Enzo] Encapsulate Enzo's PPM hydro method

public: // interface

  /// Create a new EnzoMethodPpm object
  EnzoMethodPpm(bool store_fluxes_for_corrections, ParameterGroup p);

  /// Charm++ PUP::able declarations
  PUPable_decl(EnzoMethodPpm);

  /// Charm++ PUP::able migration constructor
  EnzoMethodPpm (CkMigrateMessage *m)
    : Method (m),
      comoving_coordinates_(false),
      store_fluxes_for_corrections_(false),
      diffusion_(false),
      flattening_(0),
      pressure_free_(false),
      steepening_(false),
      use_minimum_pressure_support_(false),
      minimum_pressure_support_parameter_(0.0),
      use_gpu_(false)
  {}

  /// CHARM++ Pack / Unpack function
  void pup (PUP::er &p);

public: // virtual methods

  /// Apply the method to advance a block one timestep 
  virtual void compute( Block * block) throw();

  /// Compute maximum timestep for this method
  virtual double timestep ( Block * block) throw();

protected: // methods

  void allocate_fluxes_(Block * block, bool single_flux_array);

  void update_dual_energy_(Block * block);

  void get_color_offsets_
  (Field field, int nc, int m,
   std::vector<int> & color_offsets,
   std::vector<enzo_float> & color_field_list);

  void get_fields_
  (Field field, int m,
   enzo_float ** de, enzo_float ** te, enzo_float ** ie,
   enzo_float ** vx, enzo_float ** vy, enzo_float ** vz,
   enzo_float ** ax, enzo_float ** ay, enzo_float ** az);

#ifdef CONFIG_USE_CUDA
  void gpu_get_parameters_ (Block * block, cuPPMParameter * ppm_para);
  void gpu_get_fields_     (Block * block, cuPPMData * ppm_data);
  void gpu_put_fields_     (Block * block, cuPPMData * ppm_data);
  void gpu_free_fields_    (Block * block, cuPPMData * ppm_data);
  void gpu_ppm_sweeps_     (Block * block, cuPPMParameter & ppm_para,
                            cuPPMData & ppm_data);
#endif

  void get_fluid_properties
  ( enzo_float * gamma,
    enzo_float *dual_eta1,
    enzo_float *dual_eta2,
    int * idual);

  int set_minimum_support_
  ( EnzoBlock * block,
    enzo_float &MinimumSupportEnergyCoefficient,
    enzo_float minimum_pressure_support_parameter,
    bool comoving_coordinates);

  void set_field_floors_
  (Field field, int m, int nc, enzo_float * density,
   enzo_float * density_floor,
   enzo_float * pressure_floor,
   std::vector<enzo_float> & color_field_list);

  bool uses_dual_energy_formalism_();

  void prepare_array_
  (Block * block,int nc,
   int mx, int my, int mz,
   int gx, int gy, int gz,
   int single_flux_array,
   int * array, enzo_float * temp,
   enzo_float ** flux_array,
   int **leftface, int **rightface, int **istart, int **jstart,
   int **iend, int **jend, int **dindex, int **Eindex,
   int **uindex, int **vindex, int **windex, int **geindex, int **colindex,
   int * l3, int * u3);

  void compute_cell_widths_(EnzoBlock * block,
                            enzo_float cosmo_a,
                            int m3[3],
                            enzo_float * CellWidthTemp[3]);

  enzo_float compute_cosmo_a_(enzo_float time, enzo_float dt);

/// CPU implementation of PPM
  void cpu_compute_ppm_( Block * block );

#ifdef CONFIG_USE_CUDA
  /// GPU implementation of PPM
  void gpu_compute_ppm_( Block * block );

  void gpu_init_field_(enzo_float *& array,
                       const std::string & field_name,
                       int m, Field field);
  void gpu_init_field_
  ( enzo_float *& gpu_array, enzo_float *& p,
    const std::string & field_name,int m, Field field );

  void gpu_copy_field_ ( enzo_float *& gpu_array,
                         const std::string & field_name,
                         int m, Field field );
#endif

protected: // attributes

  bool comoving_coordinates_;
  bool store_fluxes_for_corrections_;

  bool diffusion_;
  int flattening_;
  bool pressure_free_;
  bool steepening_;

  // in the future, it may make sense to move the following parameters to
  // PhysicsFluidProps or EnzoFluidFloorsConfig
  bool use_minimum_pressure_support_;
  enzo_float minimum_pressure_support_parameter_;

  bool use_gpu_;
};

#endif /* ENZO_ENZO_METHOD_PPM_HPP */
