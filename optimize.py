import pygad # pip install pygad
from tqdm import tqdm # pip install tqdm
from rtm.objective import objectives
import numpy as np
import time

start_time = time.perf_counter()

def fitness(ga_instance, solution, solution_idx):
    calculated_objectives = objectives([(solution[0],solution[1])], [(solution[2],solution[3])])
    return tuple(map(lambda x: -x, calculated_objectives))

num_generations = 20 # Should be 150 for a complete run

progress_bar = tqdm(total=num_generations)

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
                            # PLEASE FIX: Parallel processing on the RTM simulation gives me a  "ValueError: signal only works in main thread of the main interpreter"
                            #parallel_processing=['thread', 32],
                            gene_constraint=[lambda x,v: [val for val in v if 0.0<val<0.3429],
                                            lambda x,v: [val for val in v if 0.0<val<0.241],
                                            lambda x,v: [val for val in v if 0.0<val<0.3429],
                                            lambda x,v: [val for val in v if 0.0<val<0.241]],
                            on_generation=lambda _: progress_bar.update(1))
genetic_algorithm.run()

solution, solution_fitness, solution_idx = genetic_algorithm.best_solution()
print(f"THE ANSWER: is {solution}")

print(f"Optimization completed in: {time.perf_counter() - start_time}")