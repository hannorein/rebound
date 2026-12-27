#include "rebound.h"
#include "integrator_whfast.h"
#include "transformations.h"
#include "integrator_symba.h"
#include "assert.h"
#include <math.h>



static void* create_symba_state(void) {
    struct reb_integrator_symba_state *state = malloc(sizeof(struct reb_integrator_symba_state));
    if(state != NULL) {
        state->levels = 3;
        state->r_outer = 0.15;
        state->ratio = 2.08;
    }
    return state;

}

static void fail_step(struct reb_simulation* r, const char* message){
    r->status = REB_STATUS_GENERIC_ERROR;
    reb_simulation_error(r, message);
}

static void sun_drift(const struct reb_simulation* r, struct reb_particle* dh_particles, double dt){
    struct reb_integrator_whfast_state jump = {.coordinates = REB_INTEGRATOR_WHFAST_COORDINATES_DEMOCRATICHELIOCENTRIC, .p_jh = dh_particles};
    reb_integrator_whfast_jump_step(r, &jump, dt);
}

static double weight_changing_function(double distance, double r_outer, double r_inner) {
    assert(r_outer > r_inner && r_inner > 0.0);
    assert(distance >= 0.0);
    if (distance <= r_inner) {
        return 0.0;
    }
    if (distance >= r_outer) {
        return 1.0;
    }

    const double w = (r_outer - distance) / (r_outer - r_inner);
    return 2 * w * w * w - 3 * w * w + 1;

}

static double level_weight(double distance, const double *radii, unsigned int level,
        unsigned int max_level){
    assert(level <= max_level);
    if (max_level == 0) {
        return 1.0;
    }
    if(level == 0){
        return weight_changing_function(distance, radii[0], radii[1]);
    }
    if(level == max_level){
        return 1 - weight_changing_function(distance, radii[max_level - 1], radii[max_level]);
    }
    else{
        return weight_changing_function(distance, radii[level], radii[level + 1]) - weight_changing_function(distance, radii[level - 1], radii[level]);
    }
}



struct SyMBA_Pair{
    size_t i;
    size_t j;
};




struct SyMBA_LevelLists {
    size_t* ids;
    size_t num_ids;
    size_t ids_capacity;
    struct SyMBA_Pair* pairs;
    size_t num_pairs;
    size_t pairs_capacity;
};

static void kick_pair(const struct reb_simulation* r, struct reb_particle* a,
        struct reb_particle* b, const double* radii, unsigned int level,
        unsigned int max_level, double dt){
    const double dx = b->x - a->x;
    const double dy = b->y - a->y;
    const double dz = b->z - a->z;
    const double r2 = dx * dx + dy * dy + dz * dz;
    const double distance = sqrt(r2);
    const double w = level_weight(distance, radii, level, max_level);
    if (w == 0.0){return;}
    double force_common_part = r -> G * w / (r2 * distance);
    double fi = force_common_part * a->m;
    double fj = force_common_part * b->m;
    a->vx += dt * fj * dx;
    a->vy += dt * fj * dy;
    a->vz += dt * fj * dz;
    b->vx -= dt * fi * dx;
    b->vy -= dt * fi * dy;
    b->vz -= dt * fi * dz;
}

static void level_wise_interaction_kick(const struct reb_simulation* r,struct reb_particle* dh, const struct SyMBA_Pair* pairs, size_t num_pairs,const double* radii, unsigned int level, unsigned int max_level, double dt){
    if (level == 0){
        for (size_t i = 1; i < r->N; i++){
            for (size_t j = i + 1; j < r->N; j++){
                kick_pair(r, &dh[i], &dh[j], radii, level, max_level, dt);
            }
        }
    }else{
        for (size_t k = 0; k < num_pairs; k++){
            kick_pair(r, &dh[pairs[k].i], &dh[pairs[k].j], radii, level, max_level, dt);
        }
    }
}

static int need_deeper_level(const struct reb_particle* a,const struct reb_particle* b,double radius, double dt){
    double dx = b->x - a->x;
    double dy = b->y - a->y;
    double dz = b->z - a->z;
    double r2 = dx*dx + dy*dy + dz*dz;

    if (r2 <= radius * radius) {
        return 1;
    }
    double direction = 1.0;
    if (dt < 0)
    {
        direction = -1.0;
    }
    double dvx = (b->vx - a->vx) * direction;
    double dvy = (b->vy - a->vy) * direction;
    double dvz = (b->vz - a->vz) * direction;
    double rv = dx * dvx + dy * dvy + dz * dvz;
    double v2 = dvx * dvx + dvy * dvy + dvz * dvz;
    if(rv >= 0.0){
        return 0;
    }
    double t = fmin(-rv/v2,fabs(dt));
    const double x_near = dx + dvx*t;
    const double y_near = dy + dvy*t;
    const double z_near = dz + dvz*t;
    const double r2_min = x_near*x_near + y_near*y_near + z_near*z_near;
    return r2_min <= radius*radius;
}



// reallocate
static void* grow_list(void* data, size_t* capacity, size_t item_size){
    if (*capacity > SIZE_MAX / item_size / 2){
        return NULL;
    }
    size_t next;
    if (*capacity == 0){
        next = 4;
    }else{
        next = 2 * (*capacity);
    }
    void* grown = realloc(data, next * item_size);
    if (grown){
        *capacity = next;
    }
    return grown;
}

static int collect_pair(const struct reb_particle* dh, size_t i, size_t j,double radius, double dt, int* marked, struct SyMBA_LevelLists* child){
    //Collect particles and pairs that need to be evolved at a deeper level. Return 1 if successful, 0 if size is too large.
    if (!need_deeper_level(&dh[i], &dh[j], radius, dt)){
        return 1;
    }
    if (child->num_pairs == child->pairs_capacity){
        struct SyMBA_Pair* grown = grow_list(child->pairs, &child->pairs_capacity, sizeof(*grown));
        if (!grown){return 0;}
        child->pairs = grown;
    }
    child->pairs[child->num_pairs++] = (struct SyMBA_Pair){i, j};
    const size_t ids[2] = {i, j};
    for (size_t k = 0; k < 2; k++){
        const size_t id = ids[k];
        if (marked[id]){continue;}
        if (child->num_ids == child->ids_capacity){
            size_t* grown = grow_list(child->ids, &child->ids_capacity, sizeof(*grown));
            if (!grown){return 0;}
            child->ids = grown;
        }
        child->ids[child->num_ids++] = id;
        marked[id] = 1;
    }
    return 1;
}

static int evolve_level(struct reb_simulation* r, struct reb_particle* dh,const size_t* active_ids, size_t num_active, const struct SyMBA_Pair* pairs,size_t num_pairs, const double* radii, unsigned int level, unsigned int max_level,double dt, int* marked, struct SyMBA_LevelLists* lists){
    level_wise_interaction_kick(r, dh, pairs, num_pairs, radii, level, max_level, dt / 2);

    struct SyMBA_LevelLists* child = NULL;
    if (level < max_level){
        child = &lists[level];
        child->num_ids = 0;
        child->num_pairs = 0;
        if (level == 0){
            for (size_t i = 1; i < r->N; i++){
                for (size_t j = i + 1; j < r->N; j++){
                    if (!collect_pair(dh, i, j, radii[level], dt, marked, child)){return 0;}
                }
            }
        }else{
            for (size_t k = 0; k < num_pairs; k++){
                if (!collect_pair(dh, pairs[k].i, pairs[k].j, radii[level], dt, marked, child)){return 0;}
            }
        }
    }

    const double mu = r->G * r->particles[0].m;
    for (size_t k = 0; k < num_active; k++){
        size_t id;
        if (active_ids != NULL){
            id = active_ids[k];
        }else{
            id = k + 1; // Skip the central particle
        }
        if (!child || !marked[id]){
            reb_integrator_whfast_kepler_solver(&dh[id], mu, dt, r);
        }
    }
    if (child && child->num_pairs){
        // All three substeps get the same incoming IDs and a clean mark table.
        for (size_t k = 0; k < child->num_ids; k++){
            marked[child->ids[k]] = 0;
        }
        for (unsigned int step = 0; step < 3; step++){
            if (!evolve_level(r, dh, child->ids, child->num_ids, child->pairs,
                        child->num_pairs, radii, level + 1, max_level, dt / 3, marked, lists)){
                return 0;
            }
        }
    }
    level_wise_interaction_kick(r, dh, pairs, num_pairs, radii, level, max_level, dt / 2);
    return 1;
}

static int evolve(struct reb_simulation* r, struct reb_particle* dh,
        const double* radii, unsigned int max_level, double dt){
    if (r->N <= 1){return 1;}
    int* marked = NULL;
    struct SyMBA_LevelLists* lists = NULL;
    if (max_level){
        marked = calloc(r->N, sizeof(*marked));
        lists = calloc(max_level, sizeof(*lists));
    }
    const int ok = evolve_level(r, dh, NULL, r->N - 1, NULL, 0,
            radii, 0, max_level, dt, marked, lists);
    for (unsigned int level = 0; level < max_level; level++){
        free(lists[level].ids);
        free(lists[level].pairs);
    }
    free(lists);
    free(marked);
    return ok;
}

static void symba_step(struct reb_simulation* r, void* state){
    const struct reb_integrator_symba_state* s = state;

    if (!s || s->levels == 0 || !(s->r_outer > 0.0) || !isfinite(s->r_outer) ||
            (s->levels > 1 && (!(s->ratio > 1.0) || !isfinite(s->ratio)))){
        fail_step(r, "Invalid fixed-depth SyMBA shell configuration.");
        return;
    }
    const size_t n = r->N;
    if (!n || !(r->particles[0].m > 0.0) || !(r->G > 0.0) ||
            (r->N_active != SIZE_MAX && r->N_active != n) || r->N_var || r->additional_forces || r->gravity != REB_GRAVITY_BASIC){
        fail_step(r, "SyMBA requires active particles and isolated basic Newtonian gravity.");
        return;
    }

    if (r->dt == 0.0){
        r->dt_last_done = 0.0;
        return;}

    double* radii = malloc(sizeof(double) * s->levels);
    struct reb_particle* dh_particles = malloc(sizeof(struct reb_particle) * n);

    radii[0] = s->r_outer;
    for(unsigned int i = 1; i < s->levels; i++){
        radii[i] = radii[i - 1] / s->ratio;
        // very rare case, just to prevent underflow
        if (!(radii[i] > 0.0 && radii[i] < radii[i-1])){
            fail_step(r, "Shell radii must remain positive and strictly decreasing.");
            goto cleanup;
        }
    }

    const double dt = r->dt;

    reb_transformations_inertial_to_democraticheliocentric_posvel(r->particles, dh_particles, n, n);

    sun_drift(r, dh_particles, dt / 2);

    if (!evolve(r, dh_particles, radii, s->levels - 1, dt)){
        fail_step(r, "Could not allocate SyMBA encounter lists.");
        goto cleanup;
    }

    sun_drift(r, dh_particles, 0.5*dt);

    // Advance the barycenter, corresponding to the operation on Q[0] in Python.
    reb_integrator_whfast_com_step(r, dh_particles, dt);

    reb_transformations_democraticheliocentric_to_inertial_posvel(r->particles, dh_particles, n, n);

    r->t += dt;
    r->dt_last_done = dt;


cleanup:
    free(radii);
    free(dh_particles);

    return;
}

static const struct reb_binarydata_field_descriptor fields[] = {
    {
        "Number of levels including level zero.", REB_UINT,
        "levels", offsetof(struct reb_integrator_symba_state, levels), 0, 0, 0
    },
    {
        "Outermost radius in simulation length units.", REB_DOUBLE,
        "r_outer", offsetof(struct reb_integrator_symba_state, r_outer), 0, 0, 0
    },
    {
        "Ratio of successive radii.", REB_DOUBLE,
        "ratio", offsetof(struct reb_integrator_symba_state, ratio), 0, 0, 0
    },
    {0},
};


const struct reb_integrator reb_integrator_symba = {
    .documentation = "SyMBA with geometric shells and three substeps per level.",
    .step = symba_step,
    .create = create_symba_state,
    .free = free,
    .field_descriptor_list = fields,
};
