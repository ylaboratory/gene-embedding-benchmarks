"""Scikit-learn-compatible binary MLP classifier backed by PyTorch CUDA."""

from __future__ import annotations

import copy

import numpy as np
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.model_selection import train_test_split
from sklearn.utils.validation import check_is_fitted


class TorchMLPClassifier(ClassifierMixin, BaseEstimator):
    """Binary ReLU MLP trained with Adam on one CUDA device."""

    def __init__(
        self,
        hidden_layer_sizes=(100,),
        alpha=0.0001,
        learning_rate_init=0.001,
        max_iter=200,
        early_stopping=False,
        validation_fraction=0.1,
        random_state=None,
        batch_size=200,
        tol=0.0001,
        n_iter_no_change=10,
        prediction_batch_size=1024,
        device="cuda",
    ):
        self.hidden_layer_sizes = hidden_layer_sizes
        self.alpha = alpha
        self.learning_rate_init = learning_rate_init
        self.max_iter = max_iter
        self.early_stopping = early_stopping
        self.validation_fraction = validation_fraction
        self.random_state = random_state
        self.batch_size = batch_size
        self.tol = tol
        self.n_iter_no_change = n_iter_no_change
        self.prediction_batch_size = prediction_batch_size
        self.device = device

    @staticmethod
    def _build_network(n_features, hidden_layer_sizes):
        import torch

        layers = []
        previous = n_features
        for width in hidden_layer_sizes:
            layers.extend(
                [
                    torch.nn.Linear(previous, int(width)),
                    torch.nn.ReLU(),
                ]
            )
            previous = int(width)
        layers.append(torch.nn.Linear(previous, 1))
        return torch.nn.Sequential(*layers)

    def fit(self, X, y, sample_weight=None):
        import torch

        X = np.asarray(X, dtype=np.float32, order="C")
        y = np.asarray(y, dtype=np.int64)
        if X.ndim != 2 or y.ndim != 1 or X.shape[0] != y.shape[0]:
            raise ValueError("X and y have incompatible shapes")
        if np.unique(y).tolist() != [0, 1]:
            raise ValueError("TorchMLPClassifier requires binary labels 0 and 1")
        if not torch.cuda.is_available() and str(self.device).startswith("cuda"):
            raise RuntimeError("PyTorch cannot access the assigned CUDA device")

        if sample_weight is None:
            sample_weight = np.ones(y.shape[0], dtype=np.float32)
        else:
            sample_weight = np.asarray(sample_weight, dtype=np.float32)
            if sample_weight.shape != y.shape:
                raise ValueError("sample_weight must have one value per row")

        seed = 0 if self.random_state is None else int(self.random_state)
        np.random.seed(seed)
        torch.manual_seed(seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(seed)

        device = torch.device(self.device)
        X_tensor = torch.from_numpy(X).to(device)
        y_tensor = torch.from_numpy(y.astype(np.float32)).to(device)
        weight_tensor = torch.from_numpy(sample_weight).to(device)

        all_indices = np.arange(y.shape[0])
        if self.early_stopping:
            train_indices, validation_indices = train_test_split(
                all_indices,
                test_size=float(self.validation_fraction),
                random_state=seed,
                stratify=y,
            )
        else:
            train_indices = all_indices
            validation_indices = np.empty(0, dtype=np.int64)

        train_indices = torch.as_tensor(
            train_indices, dtype=torch.long, device=device
        )
        validation_indices = torch.as_tensor(
            validation_indices, dtype=torch.long, device=device
        )

        hidden_layers = tuple(int(width) for width in self.hidden_layer_sizes)
        self.model_ = self._build_network(X.shape[1], hidden_layers).to(device)
        optimizer = torch.optim.Adam(
            self.model_.parameters(), lr=float(self.learning_rate_init)
        )
        criterion = torch.nn.BCEWithLogitsLoss(reduction="none")

        n_train = int(train_indices.numel())
        batch_size = min(int(self.batch_size), n_train)
        best_score = -np.inf
        best_state = None
        no_improvement = 0
        self.loss_curve_ = []
        self.validation_scores_ = []

        for epoch in range(int(self.max_iter)):
            self.model_.train()
            order = train_indices[
                torch.randperm(n_train, device=device)
            ]
            epoch_loss = 0.0
            epoch_weight = 0.0

            for start in range(0, n_train, batch_size):
                batch_indices = order[start : start + batch_size]
                optimizer.zero_grad(set_to_none=True)
                logits = self.model_(X_tensor[batch_indices]).squeeze(1)
                batch_weights = weight_tensor[batch_indices]
                losses = criterion(logits, y_tensor[batch_indices])
                data_loss = (
                    (losses * batch_weights).sum()
                    / batch_weights.sum().clamp_min(1e-12)
                )
                l2_penalty = sum(
                    parameter.square().sum()
                    for name, parameter in self.model_.named_parameters()
                    if name.endswith("weight")
                )
                loss = data_loss + (
                    float(self.alpha) * l2_penalty / (2.0 * n_train)
                )
                loss.backward()
                optimizer.step()

                weight_sum = float(batch_weights.sum().detach().cpu())
                epoch_loss += float(data_loss.detach().cpu()) * weight_sum
                epoch_weight += weight_sum

            self.loss_curve_.append(epoch_loss / max(epoch_weight, 1e-12))
            self.n_iter_ = epoch + 1

            if not self.early_stopping:
                continue

            self.model_.eval()
            with torch.inference_mode():
                validation_logits = self.model_(
                    X_tensor[validation_indices]
                ).squeeze(1)
                validation_predictions = (
                    validation_logits >= 0
                ).to(torch.int64)
                validation_score = float(
                    (
                        validation_predictions
                        == y_tensor[validation_indices].to(torch.int64)
                    )
                    .float()
                    .mean()
                    .cpu()
                )
            self.validation_scores_.append(validation_score)

            if validation_score > best_score + float(self.tol):
                best_score = validation_score
                best_state = copy.deepcopy(self.model_.state_dict())
                no_improvement = 0
            else:
                no_improvement += 1
                if no_improvement >= int(self.n_iter_no_change):
                    break

        if best_state is not None:
            self.model_.load_state_dict(best_state)

        self.model_.eval()
        self.classes_ = np.array([0, 1], dtype=np.int64)
        self.n_features_in_ = int(X.shape[1])
        self.loss_ = float(self.loss_curve_[-1])
        self.best_validation_score_ = (
            float(best_score) if self.early_stopping else None
        )
        return self

    def predict_proba(self, X):
        import torch

        check_is_fitted(self, "model_")
        X = np.asarray(X, dtype=np.float32, order="C")
        if X.ndim != 2 or X.shape[1] != self.n_features_in_:
            raise ValueError("X has the wrong number of features")

        device = next(self.model_.parameters()).device
        probabilities = []
        batch_size = int(self.prediction_batch_size)
        with torch.inference_mode():
            for start in range(0, X.shape[0], batch_size):
                batch = torch.from_numpy(
                    X[start : start + batch_size]
                ).to(device)
                positive = torch.sigmoid(
                    self.model_(batch).squeeze(1)
                )
                probabilities.append(positive.cpu().numpy())

        positive = np.concatenate(probabilities)
        return np.column_stack([1.0 - positive, positive])

    def predict(self, X):
        return (self.predict_proba(X)[:, 1] >= 0.5).astype(np.int64)
