import os
# One BLAS/OpenMP thread per process: the parallelism comes from one simulation per CPU core.
# Must be set before numpy is imported.
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import pygad # pip install pygad (./run.sh optimize.py installs it in the container)
import numpy as np
import time

start_time = time.perf_counter()

PENALTY = 1e9  # fitness of a layout that cannot be simulated (pygad needs finite objectives)

def fitness(ga_instance, solution, solution_idx):
    # Imported here, inside the worker process, so the parent never starts MPI/PETSc before
    # pygad forks its workers. Each worker runs simulations in its own main thread (gmsh needs that).
    from rtm.objective import objectives
    try:
        calculated_objectives = objectives([(solution[0],solution[1])], [(solution[2],solution[3])])
    except Exception as e:  # e.g. gate and vent holes overlap -> gmsh cannot mesh the layout
        print(f"layout {solution} failed: {e}")
        return (-PENALTY,) * 4
    if not np.all(np.isfinite(calculated_objectives)):  # fill stalled
        return (-PENALTY,) * 4
    return tuple(map(lambda x: -x, calculated_objectives))

num_generations = 20 # Should be 150 for a complete run

genetic_algorithm = pygad.GA(num_generations=num_generations, 
                            num_parents_mating=4,
                            fitness_func=fitness,
                            sol_per_pop=100,
                            num_genes=4,
                            init_range_low=0.000,
                            init_range_high=0.241,
                            #parent_selection_type="sss",
                            keep_elitism=1,
                            crossover_type="single_point",
                            mutation_type="random",
                            mutation_percent_genes=50,
                            # Processes, not threads: gmsh installs a signal handler, which only works
                            # in a main thread, and the FAN loop is Python (GIL). One worker per core.
                            parallel_processing=['process', os.cpu_count()],
                            gene_constraint=[lambda x,v: [val for val in v if 0.0<val<0.3429],
                                            lambda x,v: [val for val in v if 0.0<val<0.241],
                                            lambda x,v: [val for val in v if 0.0<val<0.3429],
                                            lambda x,v: [val for val in v if 0.0<val<0.241]],
                            # progress as a print, not a tqdm bar: process mode pickles the GA and its callbacks
                            on_generation=lambda ga: print(f"generation {ga.generations_completed}/{num_generations} "
                                                           f"done, {time.perf_counter() - start_time:.0f} s", flush=True))
genetic_algorithm.run()

# Pass the last generation's fitness: without it, best_solution() re-simulates the whole population.
solution, solution_fitness, solution_idx = genetic_algorithm.best_solution(genetic_algorithm.last_generation_fitness)
print(f"THE ANSWER: is {solution}")

print(f"Optimization completed in: {time.perf_counter() - start_time}")