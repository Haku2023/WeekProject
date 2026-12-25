return {
	cpp = {
		["**/*.cpp"] = {
			build = "cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug && cmake --build build/debug -j",
			program = "execute/haku_solver_d",
			-- args = { "--config", "debug", "--input", "data/input.txt" },
		},
	},

	c = {
		["**/*.c"] = {
			build = "make debug",
			program = "build/main_c",
			args = { "arg1", "arg2" },
		},
	},

	python = {
		-- pythonPath = "/home/haku/Tools/miniconda3/envs/openfoam/bin/pvpython",
		["**/*.py"] = {
			args = { "--epochs", "3", "--debug" },
		},
	},
	fortran = {
		["**/*.F90"] = {
			-- build = "gfortran -g -o main main.F90",
			build = "cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug && cmake --build build",
			program = "build/main_f",
			args = { "arg1", "arg2" },
		},
	},
}
