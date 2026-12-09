"""Edit the settings below, or use CLI overrides. Run: uv run RUNME.py."""
from argparse import ArgumentParser
from dataclasses import replace
from sim_forward import SimulationConfig, Grid, synthetic, imported, simulate 
# synthetic used to generate specimen (or you can input any images you want) Check next block here.
#simulate used to calculate the microspcpy images.
from sim_forward.export import export_run

# All physical lengths in µm; directions specify the wavevector, not stripes.
CONFIG = SimulationConfig()
SPECIMEN_PATH = None                 # grayscale TIFF / PNG, or None for synthetic
INPUT_PIXEL_UM = None                 # REQUIRED for imported images
SOURCE = None
LICENSE = None
ATTRIBUTION = None
OUTPUT_ROOT = 'outputs'
MAKE_FIGURES = True


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--input', default=SPECIMEN_PATH)
    parser.add_argument('--input-pixel-um', type=float, default=INPUT_PIXEL_UM)
    parser.add_argument('--size', type=int, help='Square camera dimension (default 256)')
    parser.add_argument('--oversampling', type=int)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--output', default=OUTPUT_ROOT)
    parser.add_argument('--no-figures', action='store_true')
    args = parser.parse_args()
    overrides = {}
    if args.size is not None: overrides['camera_shape'] = (args.size, args.size)
    if args.oversampling is not None: overrides['oversampling'] = args.oversampling
    if args.seed is not None: overrides['seed'] = args.seed
    config = replace(CONFIG, **overrides)
    grid = Grid.from_config(config)
    specimen = (imported(args.input, args.input_pixel_um, grid, source=SOURCE, license=LICENSE,
                         attribution=ATTRIBUTION) if args.input else synthetic(grid, config.seed))
    result = simulate(config, specimen)
    path = export_run(result, args.output, MAKE_FIGURES and not args.no_figures)
    print(f'Saved {path.resolve()}')
    print(f'Cutoff {config.cutoff:.4f} cycles/µm; pattern {config.pattern_frequency:.4f} cycles/µm; '
          f'stripes {1000/config.pattern_frequency:.2f} nm; beam NA {config.beam_na:.4f}')
    print('Nine SIM frames, each at the widefield exposure scale: 9× total exposure.')


if __name__ == '__main__':
    main()
