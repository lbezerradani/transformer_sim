import os, time
from geometry_2d import Transformer2D

def timer_decorator(func):
    def wrapper(*args, **kwargs):
        start = time.time()
        result = func(*args, **kwargs)
        end = time.time()
        print(f"\n>>> [TIMER] The '{func.__name__}' took {end - start:.4f}s")
        return result
    return wrapper

@timer_decorator
def run_geometry_meshing(step_filename, step_file_path, core_element_size, coil_element_size):
    geometry_2d = Transformer2D(step_filename, step_file_path, core_element_size, coil_element_size)
    geometry_2d.generate_mesh()
    geometry_2d.plot_mesh()

def main():
        step_filename = "Transformer_Drawing"

        base_dir = os.path.dirname(os.path.abspath(__file__))
        step_file_path = os.path.join(base_dir, "..", "data", step_filename+".step")

        if not os.path.exists(step_file_path):
            print(f"ERROR: Step file '{step_filename}.step' do not exist.")
        else:
            print(f"Step file '{step_filename}' located.")
            print("Enter element size for the core [mm]: ")
            core_element_size = float(input())
            print("Enter element size for the coil [mm]: ")
            coil_element_size = float(input())

            run_geometry_meshing(step_filename, step_file_path, core_element_size, coil_element_size)

if __name__ == "__main__":
    main()