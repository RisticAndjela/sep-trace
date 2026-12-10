# Data layout

PhysioNet 2019 provides one `.psv` file per patient, with one row per ICU hour.
The public training datasets A and B originate from two separate hospital systems,
**not** predefined training/validation/test partitions.

Download from the original dataset page:
https://physionet.org/content/challenge-2019/1.0.0/

Extract the files so that you have:

```
data/
  raw/
    training_setA/
      p00001.psv
      ...
    training_setB/
      p00001.psv
      ...
  demo/
    training_setA/  # tiny SYNTHETIC fixtures (not real patients)
    training_setB/
```

The code recursively finds `.psv` files within each `training_setA/B` folder.
If your archive has an extra `training/` folder, that is fine.

The original PhysioNet dataset has a CC BY 4.0 license; use the proper
attribution and check the source terms. Avoid committing tens of thousands
of patient files to the repository: it inflates Git history and makes
cloning difficult. Commit code, metadata documentation and small synthetic
fixtures; keep raw data local or link to the official source. Do not
publish generated analyses containing patient-identifying information.

Reference:
Reyna et al., PhysioNet Challenge 2019 (v1.0.0)
https://doi.org/10.13026/v64v-d857
