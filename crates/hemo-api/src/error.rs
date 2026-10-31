use axum::{
    Json,
    http::{StatusCode, header},
    response::{IntoResponse, Response},
};
use hemo_core::Error;
use hemo_dataset::StoreError;
use hemo_lifecycle::SessionError;
use hemo_twin_state::TwinError;
use serde_json::json;

pub(crate) struct ApiError(pub StatusCode, pub &'static str, pub &'static str);
pub(crate) type Result<T> = std::result::Result<T, ApiError>;
impl ApiError {
    pub fn bad(message: &'static str) -> Self {
        Self(StatusCode::BAD_REQUEST, "invalid_request", message)
    }
    pub fn busy() -> Self {
        Self(
            StatusCode::SERVICE_UNAVAILABLE,
            "capacity",
            "service work capacity reached",
        )
    }
    pub fn internal() -> Self {
        Self(
            StatusCode::INTERNAL_SERVER_ERROR,
            "internal",
            "operation failed",
        )
    }
    pub fn large() -> Self {
        Self(
            StatusCode::PAYLOAD_TOO_LARGE,
            "payload_too_large",
            "request exceeds byte limit",
        )
    }
}
impl IntoResponse for ApiError {
    fn into_response(self) -> Response {
        let mut response = (
            self.0,
            Json(json!(crate::outputs::ErrorBody {
                error: crate::outputs::ErrorDetail {
                    code: self.1,
                    message: self.2
                }
            })),
        )
            .into_response();
        if self.0 == StatusCode::UNAUTHORIZED {
            response.headers_mut().insert(
                header::WWW_AUTHENTICATE,
                "Bearer".parse().expect("static header"),
            );
        }
        if self.0 == StatusCode::SERVICE_UNAVAILABLE {
            response
                .headers_mut()
                .insert(header::RETRY_AFTER, "1".parse().expect("static header"));
        }
        response
    }
}
impl From<Error> for ApiError {
    fn from(e: Error) -> Self {
        match e {
            Error::InvalidInput(message) => {
                Self(StatusCode::UNPROCESSABLE_ENTITY, "invalid_input", message)
            }
            Error::ResourceLimit(message) => {
                Self(StatusCode::UNPROCESSABLE_ENTITY, "model_limit", message)
            }
            Error::Numerical(message) => Self(
                StatusCode::UNPROCESSABLE_ENTITY,
                "numerical_failure",
                message,
            ),
            Error::Unsupported(message) => {
                Self(StatusCode::NOT_IMPLEMENTED, "unsupported", message)
            }
            Error::Cancelled => Self(StatusCode::CONFLICT, "cancelled", "simulation cancelled"),
        }
    }
}
impl From<TwinError> for ApiError {
    fn from(e: TwinError) -> Self {
        match e {
            TwinError::Model(e) => e.into(),
            TwinError::Busy => Self(
                StatusCode::CONFLICT,
                "simulation_busy",
                "simulation already in progress",
            ),
            TwinError::StaleSimulation => Self(
                StatusCode::CONFLICT,
                "stale_simulation",
                "twin state changed during simulation",
            ),
            TwinError::UnknownRevision => {
                Self(StatusCode::NOT_FOUND, "not_found", "revision not found")
            }
        }
    }
}
impl From<SessionError> for ApiError {
    fn from(e: SessionError) -> Self {
        match e {
            SessionError::Twin(e) => e.into(),
            SessionError::Model(e) => e.into(),
            SessionError::NotFound => Self(StatusCode::NOT_FOUND, "not_found", "session not found"),
            SessionError::Expired => Self(StatusCode::GONE, "expired", "session expired"),
            SessionError::Closed => {
                Self(StatusCode::GONE, "closed", "session is closing or closed")
            }
            SessionError::Lock => Self::internal(),
            SessionError::Storage(e) => e.into(),
            SessionError::RecoveryRequired => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "recovery_required",
                "scientific recovery must finish before creating sessions",
            ),
            SessionError::ComparisonsUnavailable => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "comparison_unavailable",
                "managed comparisons are not configured",
            ),
            SessionError::ComparisonRecoveryRequired => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "comparison_recovery_required",
                "comparison journal recovery must finish before starting a comparison",
            ),
            SessionError::ComparisonRetentionPending => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "comparison_retention_pending",
                "comparison retention is pending; retry the existing comparison",
            ),
            SessionError::StudiesUnavailable => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "study_unavailable",
                "managed studies are not configured",
            ),
            SessionError::StudyRecoveryRequired => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "study_recovery_required",
                "study journal recovery must finish before starting a study",
            ),
            SessionError::StudyRetentionPending => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "study_retention_pending",
                "study retention is pending; retry the existing study",
            ),
            SessionError::RetentionPending => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "retention_pending",
                "scientific checkpoint pending; operation may have taken effect; inspect session status before retrying",
            ),
        }
    }
}
impl From<StoreError> for ApiError {
    fn from(e: StoreError) -> Self {
        match e {
            StoreError::NotFound => {
                Self(StatusCode::NOT_FOUND, "not_found", "dataset case not found")
            }
            _ => Self(
                StatusCode::SERVICE_UNAVAILABLE,
                "dataset_unavailable",
                "dataset storage unavailable",
            ),
        }
    }
}
